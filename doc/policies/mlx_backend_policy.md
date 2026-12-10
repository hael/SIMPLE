# MLX backend policy: the GPU route of the polar calculator

Scope: the GPU route that SIMPLE's polar Fourier calculator (`polarft_calc`, `src/main/pftc`) takes through
mlx-fortran for the dense probability table of `refine=prob`; the build option that brings the library in, the
run-time key that chooses the route, the seam between host and device code, the budget, and the tests. Status:
measured on Apple silicon (the M5 Ultra) only. Not validated on NVIDIA cards or with a CUDA MLX inside SIMPLE
(section 9). The plan and its record are `doc/implementation_notes/planned/mlx_backend_polar_matching.md`
(contract, architecture, decisions) and its report beside it (measurements).

## 1. What the route is

The dense table's fill (`eul_prob_fill`) scores every particle of a batch against every reference (the *rows*:
each pair's loss at every in-plane rotation and a keyed draw from it), keeps each particle's likely references (its *candidate pool*),
runs the *joint in-plane screen* on each candidate pair, the rows of the particle's copies shifted to every point
of the shift map's lattice (each pair's mode over shift and rotation jointly, and the physical width of its shift), keeps the widths under each state's budget, and refines
the best few by searches in the map's cells. The fill has two routes, extensions of one object:

| Route | Type | Rows | Joint in-plane screen | Seeds, candidate pools, budget, searches |
| --- | --- | --- | --- | --- |
| CPU (the default) | `eul_prob_fill_blocks` | `score_block_posterior`, blocks of 16 particles on the host's threads | `shiftrows_copies`, `shiftrows_joint_inpl_screen` on the host's threads | host's threads |
| GPU | `eul_prob_fill_tiles` | the calculator's device, a tile of one half's particles at a time | the calculator's device, the tile's candidate pairs | host's threads |

Only the map path of the dense 3D table has a GPU form (shifts on, `shift_sigma > 0`). Everything else stays on the
CPU route under any key: the seeded path (`shift_sigma = 0`), the neighbourhood (`prob_neigh`) and 2D tables, the
students' fills, `prob_post_diag`, the classic strategies, reconstruction. A step never mixes routes.

The CPU route is the definition: the device's rows are float32-close to `score_block_posterior`'s, its draws use the
host's keyed variates, and its joint in-plane screen reproduces `simple_polarft_shiftrows.f90` (the host's copies are uploaded; the
device sums, transforms and reduces them; ties take the first copy and the first rotation, as on the host).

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
may run different routes.

SIMPLE sets no environment variable for MLX, in a job script or in the process. The device's engines sum over the
band with kernels of their own and use none of the library's matrix products, which on a GPU with matrix units
are not full float32 unless the environment says so. `info_machine` reports whether the library's products are
full float32; it refuses nothing for it.

## 4. The seam

The MLX code is apart from the CPU code, by objects:

- *The port* (`src/main/pftc/simple_pftc_device.f90`): two abstract types in host terms. `pftc_device` is the
  resident state of an iteration of a part (the references of both halves): `load_refs`, `tile_capacity`,
  `open_tile`, `owns`, `describe`, `kill`. `pftc_tile` is one tile: `submit_rows`, `collect_rows`,
  `submit_joint_inpl_screen`, `collect_joint_inpl_screen`, `kill`, its steps checked in that order.
- *The calculator* holds `class(pftc_device), allocatable :: device`; allocated, it is the GPU route (no flag
  beside it). `adopt_device` before `memoize_refs`, the load at `memoize_refs`, the release at `kill`. Its tile
  calls (`simple_polarft_tiles.f90`) gather the calculator's arrays for a tile's labels, check that the device
  opened the tile against the references it holds now, and call the port, from one thread outside every parallel
  region.
- *The factory* (`simple_pftc_device_factory.f90`) makes the device; it and the look at the node
  (`src/main/mlx/simple_gpu_device.f90`) are the only files that test `USE_MLX`.
- *The device* (`src/main/pftc/mlx/`, compiled only with MLX): the resident state (`simple_pftc_device_mlx.f90`),
  the references (`_refs_mlx`), a tile (`_tile_mlx`), the rows' engine (`_rows_mlx`) and the joint in-plane screen's engine
  (`_joint_inpl_screen_mlx`). Device code imports the port, the general GPU classes, its class's constants and mlx-fortran,
  never a host class.
- *The general GPU classes* (`src/main/mlx/`): the route, the budget and the traffic compute and record and name no
  library; the look is the one that speaks to it.
- *The construction site*: the matcher's pass (`refine3D_exec`, `prep_pftc_device` in
  `simple_matcher_ptcl_batch.f90`) asks the route once and makes both objects that carry it: the calculator's
  device and the table's fill (`set_fill`). No `if` chooses a route in the table, the fill, a stage or a scoring
  routine.
- *The stand-in* (`src/main/commanders/test/simple_test_pftc_host_device_fixture.f90`, test code): the port
  implemented on the host with the CPU kernels, so the tile route runs in every build.

`scripts/simple_check.py mlx_seam` (in the fast gate) holds the seam with planted violations shown to fail:
`USE_MLX` only in factories and the look, each with both branches; `use mlxf` only in device folders and the look;
a device folder imported only inside it and by its class's factory; a device file importing only intrinsic modules,
mlx-fortran, its class's port, the general GPU classes, its own folder, kinds and the error routine, and its own
class's constants; a port importing kinds only; no name ending in `_mlx` outside device folders; no matrix product
of the library in device code. In a build with MLX the fast gate also runs mlx-fortran's checker of handle
lifetimes (`share/mlxf/check_consumer.py`) on the device files.

## 5. The budget and what a part logs

A part on the GPU route takes the device's memory as the library reports it (on a Mac the recommended working
set) divided by the parts sharing the device (`nparts` on one machine), less a reserve of 4 GiB for the runtime:
its share. Half of the share, at least 64 MiB and at most 1 GiB, is the tile's; MLX's cache is capped at what the
tile and the resident references leave of the share (at least 256 MiB).
The rows' tile capacity (particles of one half, in whole engine tiles of 64) and the joint in-plane screen's chunks (candidate pairs of
one map) are cut so that what is alive during one evaluation fits the tile; the memory rule (MLX's peak less the
resident references within the budget's tile) is asserted by the device tests and read from the records of every
GPU run.

A part logs `>>> COMPUTE ROUTE <route and reason>` and, on the GPU route, `>>> GPU BUDGET <share, tile, resident,
cache cap>`. Its BENCH record (`BENCH/REFINE3D_BENCH_PART<n>.txt`) holds the route, the budget, the tile and the
resident bytes, the library calls (zero on the CPU route), the GPU's start-up (the look, the device, the
references), the bytes sent (reference terms, particle terms, candidate pairs, variates) and fetched (dense results,
joint screen results), MLX's peak and active memory, and the fill's route, tiles and the device calls' seconds (rows'
submits and collects, joint in-plane screen's submits and collects).

## 6. Tests and where they run

| What | Where | Holds |
| --- | --- | --- |
| `unit_pftc_align2D3D`, suites `polar device` and `fill tiles` | fast gate, every build | the device's lifecycle and contract on the stand-in (and the GPU where usable); one case of the tile fill on the stand-in against the block fill, byte for byte |
| `mlx_seam` check; the checker of handle lifetimes | fast gate (the checker in builds with MLX) | section 4's rules |
| `test=gpu_route mlx=auto` or `mlx=yes` | CTest platform entry `mlx`, registered only with `USE_MLX=ON` | the route's table, the traffic, the device on the GPU (rows; the joint in-plane screen's acceptance in suite `polar device joint inpl joint in-plane screen`), the node's look |
| `test=lib_polar_matching` | nightly library entry, every build | the stand-in's matrix (one, two, four states; capacities 1, 7, a half; one thread and a team) with the rows and the joint in-plane screen through the port, byte for byte; with a usable GPU the tile fill on it: repeatable, the same at one thread and a team, within the changed-draw rule and the width bound of the CPU fill |
| `test=polar_matching_bench suite=mlx` | by hand | the dense and joint in-plane screen acceptance at the benchmark's sizes (1,000 and 2,500 directions, one, two and four states) |
| `solve3D mlx=yes` on the real-data sets | by hand | the real-data verdict against a CPU before-profile |

The tolerances the tests hold (frozen with the plan): a dense row within 2e-6 of the row's largest distance of the
block kernel's; changed draws at most twice the host's own per-pair kernel's count plus two and at most 10 in 10,000
pairs; a mode's loss of the joint in-plane screen within 2e-6 of the host's rows' and its width within 1e-3 pixels; what the refinement
ends with after either joint in-plane screen, the pairs worse less those better beyond 0.01 of a log-probability within twice the
root of their sum plus one; with the key off every result byte for byte the CPU route's.

## 7. What was measured

On the M5 Ultra (MLX 0.32.4, mlx-c 0.8.0), beta-galactosidase and streptavidin, ten seeds a set, 3 parts of 10
threads: the GPU route with the rows and the joint in-plane screen on the device passes the real-data verdict on both sets (the
median final resolution inside the CPU before-profile's range, no run outside it widened by one Fourier shell). On
beta-galactosidase the route takes about 17 s off the 140 s of the dense iterations' wall (the fill's slowest part
loses 22 s; the GPU's start-up in every part and iteration gives back 4 s); on streptavidin the median run is 10 %
shorter than with the rows alone on the device. The numbers, the spreads and the wall account are in the report
beside the plan.

## 8. Known limits

- The joint in-plane screen uploads the host's copies of a whole tile: a part's resident set grows with the tile (on
  beta-galactosidase 7 GB at 3 parts of 10 threads, 11 GB at 1 part); no budget counts them.
- One thread submits to the device while the team waits: where the device's joint in-plane screen takes as long as the host's team
  did (one part of ten threads on beta-galactosidase), the GPU route is not faster.
- The load counts the joint in-plane screen at its least size (one pair of one copy); a pair whose copies alone exceed the budget's
  tile would stop the part after the route is taken.
- A part is a new process each iteration: every iteration pays the GPU's start-up (0.1 s a part on the M5).

## 9. Not validated

- NVIDIA: a CUDA MLX built inside SIMPLE, the device's kernels compiled from their CUDA sources, a card's memory read
  as a budget, and one binary on nodes with and without the driver: the plan's Blackwell visit, steps 1 to 8, none of
  them run yet. Until its steps 1 to 5 pass on an NVIDIA node, `mlx=auto` is not recommended there.
- The build without MLX on x86 Linux is checked by the maintainer's session before a commit.
- The searches in the cells on the device (the plan's held Phase 6).
