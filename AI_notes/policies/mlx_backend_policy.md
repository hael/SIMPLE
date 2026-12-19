# MLX backend policy: the GPU route of the polar calculator and of the particle

Scope: the GPU route that SIMPLE's polar Fourier calculator (`polarft_calc`, `src/main/pftc`) takes through
mlx-fortran for the probability tables of `refine=prob` and `prob_neigh`, and the route a particle takes with it
(its preparation, its residual and its insertion, section 11); the build option that brings the library in, the
run-time key that chooses the route, the seam between host and device code, the budget, and the tests. Status:
workflow timings on Apple silicon (the M5 Ultra). Section 9 records the scope of the Blackwell run.
The plans and their records are `AI_notes/notes/planned/mlx_backend_polar_matching.md`
(contract, architecture, decisions) with its report, `mlx_backend_tile_pipeline.md` beside it with its report (the
tile route that sections 7 and 8 measured, removed since), and `gpu_particle_flow.md` (the route of sections 1, 4,
5, 6 and 11).

## 1. What the route is

The dense table's fill (`eul_prob_fill`) scores every particle of a batch against every reference (the *rows*:
each pair's loss at every in-plane rotation and a keyed draw from it), keeps each particle's likely references
(its *pool*), searches each pooled pair over shift and rotation jointly, and gives the table the refined loss of a
pair where it is below the drawn one. The fill has two routes, extensions of one object:

| Route | Type | Rows and pool | Shift search of the pooled pairs |
| --- | --- | --- | --- |
| CPU (the default) | `eul_prob_fill_blocks` | `score_block_posterior`, blocks of 16 particles on the host's threads; the pool on the host | the joint in-plane screen on the polar shift map's lattice (`shiftrows_copies`, `shiftrows_joint_inpl_screen`), then gradient searches in the best cells |
| GPU | `eul_prob_fill_flow` | the calculator's matching device, a tile of 64 particles of one half at a time | the device: a screen on a hexagonal lattice of shifts at every second rotation, then a quadratic fit of the best pairs |

*The GPU route's search is its own.* The lattice is hexagonal with a spacing of 0.36 of the wavelength of the
screen's last shell, at most 96 shifts, the shell lowered (never below half the band) until the shifts fit
(`match_shift_lattices`, constants `PFTC_SCREEN_*` in `simple_defs_pftc.f90`). A particle searches the window of
the shift range, the disk of its shift prior (on half the band), or, not yet centred under a prior, the host's
centring lattice first and then the window about the centre found. Of each state's screened pairs the best
(`projs_ns` over the states) are fitted: the loss at nine nodes half a lattice step apart at five to fifteen
rotations about the mode, a least-squares quadratic stepped at most 0.75 of a node step, two Newton steps of at most
half a step at three rotations, and the loss there (`PFTC_FIT_*`). The CPU route is not its definition: the
double-precision reference of the tests is (section 6), and against the CPU route the search is judged by rule:
a particle's best loss worse by more than one nat for at most 1 % of particles and for fewer than better.

*What stays the host's.* The seeds, the temperatures, the keyed variates (one a pair, `RND_FAM_INPL`), the table's
keep rule and the assignment. For a tile the host gathers once what does not depend on a reference: each
particle's transform under its transfer function with the half's weights, its weighted transfer function, its
norms and temperatures, its variates (`polarft_calc%match_terms`); where the pass's particles were prepared on the
device (section 11) the tile's terms are made there from the batch's transforms and the host hands over the
weights, the temperatures and the variates alone. The device makes the spectra of the particles
and of the references over the rotations, truncated to the angular orders an object inside the mask holds on each
shell (the cut-off follows the cropped box and the mask's radius with its soft edge), sums them pair by pair,
transforms back to every rotation, draws, pools, screens and fits, and returns the rows and the refined pairs.
Every draw is keyed on the particle and the reference, so a table is the same bytes at one thread and at any team,
and the same again.

*What takes the route.* A pass's steps are named by its object (`matcher_gpu_pass`, `l_match` and `l_view`): the
map path of the dense 3D table (shifts on, `shift_sigma > 0`, `objfun=euclid`); the neighbourhood table's fill
in the `state` mode and, without `cont_view`, the `geom` mode on the map path (every reference of every state
scored, in `geom` those of the particle's cone alone), and in the modes `shc` and `snhc` without shifts (every
reference's row and least loss from the device, the keyed walk on the host: a pass of rows alone, loaded without
lattices); and the cost of the neighbourhood table's continuous view solves (`prob_neigh` with `cont_view`,
section 10). The [refine3D policy](3D/refine3D_policy.md), section 8, has the table of what each route scores.
Other matching paths stay on the CPU route under any key: the seeded path (`shift_sigma = 0`), `shc` and `snhc`
with shifts, the 2D tables, `prob_post_diag`, `objfun=cc` and the classic strategies. Several states, cropped and uncropped passes and rings of up to
2,040 rotations run on the device; a larger ring is refused at the load by a status and the pass takes the CPU
route under `mlx=auto`.
The separate [MLX reconstruction policy](mlx_reconstruction_policy.md) describes the GPU route of the PCG master.
The [MLX reprojection policy](mlx_reprojection_policy.md) describes the GPU route of the model's polar projection.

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

An input of `refine3D`, `solve3D` and `reconstruct3D` (and of the programs that run them), read once by the pass's
route (`compute_route`):

| `mlx=` | Build without MLX | Node without a usable GPU, or without custom kernels | GPU usable, device refused at its construction or load | GPU usable, device loaded |
| --- | --- | --- | --- | --- |
| `no` (default) | CPU route | CPU route | not tried | not tried |
| `yes` | refused at the parameters' check | the part stops with the reason | the part stops with the library's message | GPU route |
| `auto` | CPU route, said in the log | CPU route, said in the log | CPU route, the library's message in the log (a shared-memory run; a distributed master hands its parts `yes` or `no`) | GPU route |

*One route a run.* A distributed master decides the route of all its parts and hands each part `yes` or `no`,
never `auto` (`parts_mlx_key`, `src/main/mlx/simple_gpu_open.f90`): `yes` and `no` as given; under `auto` the
plan's choice where there is a plan (a plan without a GPU lane is `no` for the master too), otherwise one look of
the master's own at its node. The refine3D master and the PCG service's queue dispatch set the key on the parts'
job description; the master's own steps keep the key the user gave. A part that receives `yes` and cannot take
the GPU route stops. A shared-memory run decides in its process, as a part does.

Every route of a process is opened by one routine (`open_gpu_route`, beside `compute_route`): the route from the
key, the look at the node (`gpu_device`: four checked calls of the library, and whether custom kernels compile and
run) where the key asks for one, and on the GPU route the budget of the parts that share the device
(`gpu_share_count`) with the plan's cache cap where the part was planned. Its callers are the matcher's pass, the
lone residual device (`new_alone`), the reprojection model and the PCG master; a pass with no GPU form opens its
route with the reason (`no_form`) and no look. Then the device is made and its references loaded. The matching
device is refused at the load when the work share cannot hold two tiles' rows and one chunk of the screen, or the
largest batch the pass will hold on the device beside one chunk (section 5), when the ring is no multiple of four
or longer than 2,040 rotations, when the pass has more than 65,536 directions, when an upload fails or when a
kernel is refused; the load makes every kernel and runs the references' ones. After the load nothing changes the
route: a later failure stops the part (under `auto` too, as the master chose for every part).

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

- *The port* (`src/main/pftc/simple_pftc_device.f90`), in host terms: `pftc_match_device` (`load` a pass's
  references and lattices, `match` a batch's tiles, `describe`, `kill`), the pass's set-up (`pftc_match_setup`, its
  lattices `pftc_shift_lattice`), and `pftc_match_source`, the host's side of a match: the device asks it for a
  tile's labels and terms (`labels`, `gather`) and hands it the tile's rows and refined pairs (`take_rows`,
  `take_pairs`). A negative variate marks a pair that is not scored (a reference outside a particle's cone): it
  gets no row and no place in the pool. A pass that refines no pair (`nper` 0) is one of rows alone: its tiles
  name no lattice and `take_rows` also gets every pair's least loss over the rotations. A pool holds at most
  4,096 references a state (`PFTC_POOL_STATE_CAP`: what a group's on-chip memory sorts; a longer row is sorted in
  chunks and merged), and a pass of more than 65,536 directions is refused at the load.
- *The calculator* holds `class(pftc_match_device), allocatable :: matcher`; allocated, the dense fill matches
  there. `adopt_matcher` after `new`, `load_matcher` once the references are memoised and the iteration's model is
  set (the load takes the refined count), the release at `kill`. Its calls (`simple_polarft_match.f90`) make the
  lattices, gather a tile's terms, check that the device was loaded against the references held now, and call the
  port from the primary thread; a match on other references, or before a load, stops.
- *The factory* (`simple_pftc_device_factory.f90`) makes the device; it and the look at the node
  (`src/main/mlx/simple_gpu_device.f90`) are where the polar route tests `USE_MLX`.
- *The device* (`src/main/pftc/mlx/simple_pftc_match_device_mlx.f90`, compiled only with MLX): the kernels' texts,
  the resident references, a pass's lattices and a match's tiles and chunks. Device code imports the port, the
  general GPU classes, its class's constants and mlx-fortran, never a host class.
- *The general GPU classes* (`src/main/mlx/`): the route, the budget and the traffic compute and record and name no
  library; the look is the one that speaks to it.
- *The construction site*: the matcher's pass (`refine3D_exec`) makes one `matcher_gpu_pass`
  (`simple_matcher_gpu_pass.f90`), which asks the route once and holds what carries it: the budget, the traffic,
  the calculator's matching device and, for the view solves, the view calculator's. Its `load_match` loads the
  pass and gives the table its fill (`set_fill`); a refused load leaves the block fill under `mlx=auto` and stops
  under `mlx=yes`. The dense table takes its route as an object (`set_fill`): no `if` chooses there. The
  neighbourhood table keeps the form its load took (`match_form`), and one `if` at the head of its batch fill sends
  the batch to the device's fill or to its host searches; the matcher asks the pass's object where a residual is
  taken.
- *An array left on the device* (`src/main/mlx/simple_gpu_array_device.f90`, the abstract `gpu_array`: a count, its
  bytes, `kill`): what one device hands another without a fetch (a batch's polar transforms from the preparation
  to the matching and the view devices, its observations to the insertion). The host holds it as
  `class(gpu_array), allocatable` and reads nothing of it; its one implementation is
  `src/main/mlx/mlx/simple_gpu_array_mlx.f90`.
- *The stand-in* (`src/main/commanders/test/simple_test_pftc_match_fixture.f90`, test code): the port implemented
  by the double-precision reference (`simple_test_pftc_ref_fixture.f90`), so the route's fill runs in every build.
- *The kernels' two backends.* A kernel has one text, and a header before it built from one shared text
  (`src/main/mlx/mlx/simple_gpu_kernel_text.f90`): `GPU_KERNEL_CUDA_PLAIN` gives Metal's names for the grid and a
  group's threads a plain CUDA form (a group of 32 threads is a warp, a group reduction a shuffle, threadgroup
  memory is shared memory, a barrier `__syncthreads`, a thread's place in the grid its block's offset and its
  index), and `GPU_KERNEL_PLAIN` puts it with the precise functions under `K_` names for kernels written without
  vector types (the preparation's, the insertion's, the view's, the projector's; the view and the projector add
  their own spellings after it). The matching device's header (`HDR`) includes the group matrices under Metal and
  adds to the plain form the vector types and the 8 by 8 products (a thread holds two elements and reads its
  operands where they lie). No device writes a prefix of its own. `scripts/mlx_cuda_text.py`
  reads the texts from the device sources and checks them on a machine without a CUDA toolkit (section 6). Nothing
  is claimed for CUDA's speed or results until a CUDA host has run them (section 9).

`scripts/simple_check.py mlx_seam` (in the fast gate) holds the seam with planted violations shown to fail:
`USE_MLX` only in factories and the look, each with both branches; `use mlxf` only in device folders and the look;
a device folder imported only inside it and by its class's factory; a device file importing only intrinsic modules,
mlx-fortran, its class's port, the general GPU classes, its own folder, the array holder's folder
(`src/main/mlx/mlx/`: the holder and the kernels' shared text, which any class's device file may import and no host
file, port or factory), kinds and the error routine, and its own class's constants. The PCG workspace
(`src/main/opt/simple_pcg_workspace.f90`) is checked as a port of the class `opt`: the reconstruction's device
imports it. A port may import intrinsic modules or use an `only` list from
`simple_defs`, its own class's constants (`simple_defs_<class>`) or another checked port.
Host sources, ports and the node probe may neither use names ending in `_mlx` nor be named `*_mlx.f90`.
Device code imports `mlxf` with an `only` list that excludes the library's matrix products. In a build with MLX
the fast gate also runs mlx-fortran's checker of handle lifetimes (`share/mlxf/check_consumer.py`) on the device files.

## 5. The budget and what a part logs

A part on the GPU route takes the device's memory as the library reports it (on a Mac the recommended working
set) divided by the parts that share the device (those that run at once on one machine: the lanes of a planned
layout, otherwise `nparts` or, where fewer, `ncunits`), less a reserve for the runtime: its share. The reserve is
4 GiB where the device's memory is the host's (Metal) and 1 GiB on a card with its own memory (CUDA, where a
part's context was measured at 0.4 to 0.7 GiB); `gpu_runtime_reserve` owns both, for the budget and for the
resource plan. Half of the share, at least 64 MiB and at most 4 GiB, is the *work share* of a match in flight
(`gpu_budget%work_bytes`); the view cost's device keeps the tile of at most 1 GiB (`tile_bytes`, section 10), and
MLX's cache is capped at what the tile and the resident references leave of the share (at least 256 MiB).

What a match holds alive is counted at the load: the rows of the tiles alive at once (two; a tile's particle terms,
spectra, sums and rows) and the screen's chunks in flight. A chunk is at most 32 particles of a tile with their
pools, cut in blocks of 32 references, and counts every array alive while it is screened: a centred tile's chunk
holds the centring lattice's beside the centred lattice's, every other tile's its lattice's alone
(`pftc_match_alive_chunk_bytes`); a lattice of many shifts with the whole pool (the prior's
disk of streptavidin: 544 to 592 shifts, 0.9 to 1.1 GB a chunk) is why the work share's cap is above the tile's.
Up to three chunks are in flight (`eval` is asynchronous and nothing waits a tile); the load lowers that number
until the rows and the chunks fit the work share, and refuses the pass by a status when one chunk does not. A
batch held on the device is counted at each match, once as it stands and once for each tile's rows (a tile's
terms take its bytes again), and lowers the chunks in flight of that call. Where one chunk fits, the device is
waited for after each collected chunk: the library releases a chunk's arrays late, and unwaited the next chunk is
made beside them. With two or three chunks in flight nothing waits, and the peak has been a tenth above the count
(at a quarter of the share); a pass with whole pools whose count is within a tenth of the work share at two or
three chunks in flight is therefore not covered by the count, and no set run so far is one. The count takes a
chunk's pools as whole, which a single-state pass is far from; it binds in a dense pass over several states
(7,500 references on 64 shells leave one chunk in flight), a regime the device tests do not reach.

The memory rule (MLX's peak less the resident bytes within the work share) is asserted by the device tests and
read from the records of every GPU run; the record's resident bytes are the most the budget held at once in the
pass (`gpu_budget%resident_top_bytes`), the kept observations included. These sizes are the port's
(`pftc_match_work_bytes` and the functions under it, `pftc_match_flight_bytes` with its held batch,
`pftc_match_resident_bytes`, in `simple_pftc_device.f90`; a held batch's bytes are `ptcl_prep_held_bytes` in
`simple_ptcl_prep_device.f90`, beside the holders the preparation makes): the device sizes itself by them, and the
resource plan charges a GPU part from the parameters through the same functions (`gpu_part_device` in
`simple_refine3D_demand.f90`, by `match_resident_bytes` and `match_work_bytes` of the calculator): the references
resident, the work at three chunks in flight, and with the particles on the device a held batch per particle. A
part's RESOURCES record calls the same routine, so the plan's charge stands beside the part's measurement. The
pass tells the calculator the largest batch it will hold (`expect_held`, its bytes the preparation device's
`held_bytes`: its slots in whole chunks) before the load, and the load refuses a pass where that batch leaves no
room for one chunk beside the tiles' rows.

A kernel's on-chip memory is fixed (32 KiB a threadgroup), so the transforms' kernels are made by the ring: to
508 rotations 16 columns a group, to 1,020 eight, and to 2,040 eight with the spectra in two passes, the screen's
quarter turn in two halves and the rows' draw over two halves in three passes (1.5 times the transform's work).

A part logs `>>> COMPUTE ROUTE <route and reason>` and, on the GPU route, `>>> GPU BUDGET <share, tile, resident,
cache cap>` and, on CUDA, `>>> GPU KERNEL CACHE <directory>` (`none:` and the reason where no directory is in
effect). Its BENCH record (`BENCH/REFINE3D_BENCH_PART<n>.txt`) holds the route, the budget, the tile, the work
share (`match3D GPU work share (bytes)`) and the resident bytes, the library calls (zero on the CPU route), the
GPU's start-up (the look, the device, the references), the bytes sent (reference terms, particle terms,
variates, candidate pairs; with the particles on the device also raw images, particle numbers, poses) and fetched
(`dense results`, `joint screen results`, `view cost sums`; particle powers, residuals, accumulators; `particle transforms` and `observations` are the tests'), the observations kept for the insertion (`match3D GPU kept observations (bytes)`, the batches that
kept theirs and those prepared again), MLX's peak and active memory, and the fill's route (`fill route: flow`), its tiles
(`fill tiles`) and the seconds of the device's matches (`fill device match (s)`). `GPU device wait (s)` is the
seconds the part's thread spent inside the library's evaluations (the device at work for this part, or queued
behind another part's work), and `GPU device busy fraction` is that over the table fill's wall (the searches' wall
in a pass without a table). The parts' waits summed over one fill say how full the device is: near 1 or above, it
is the limit. The kernel cache adds no line to the record: the start-up's look and device seconds show a filled
cache, and `info_machine` the directory.

## 6. Tests and where they run

| What | Where | Holds |
| --- | --- | --- |
| `unit_pftc_align2D3D`, suites `polar match`, `polar device`, `polar reference` and `fill flow` | fast gate, every build | the lattices' rules; the device's contract on the stand-in (its lifecycle, a refusal by status, and the stops of a second device, a match before a load, on other references and after a refusal, each a process of its own); the reference against the host; one case of the fill on the stand-in against the block fill |
| `mlx_seam` check; the checker of handle lifetimes | fast gate (the checker in builds with MLX) | section 4's rules |
| `test=gpu_route mlx=auto` or `mlx=yes` | CTest platform entry `mlx`, registered only with `USE_MLX=ON` | route selection, traffic, the matching device's stages against the reference with their planted errors, projector, continuous view, PCG reconstruction and node capability |
| `test=gpu_route`, suites `particle preparation`, `insertion device`, `polar matching device` (residuals, held particles), `continuous view` (residuals) and `PCG reconstruction` (the pass without room) | as the row above | section 11's devices against the reference in double precision and against the host, with planted errors |
| `test=lib_polar_matching` | nightly library entry, every build | the fill on the stand-in against the block fill at one to three states; the reference's matrix against the host; with a usable GPU the device's stages against the reference (cropped and not; one to three states; the three transfer-function modes; 224, 300, 324, 676, 704, 1,068 and 2,040 rotations; the refusal above), and the fill on the device against the fill on the stand-in: repeatable, the same at one thread and a team |
| `scripts/mlx_cuda_text.py check` and `run` (steps `cuda-texts*` of `scripts/run_mlx_qualification.sh`) | by hand, where a clang is found | every kernel's text through clang's CUDA front end; the unit cases of the matching kernels on the host, a block's threads meeting at barriers and shuffles, the CUDA reading against the Metal reading on the same inputs; each with planted errors that must fail |
| `scripts/run_mlx_qualification.sh cuda`, steps `kernel-cache-*` | by hand, CUDA | `test=gpu_route mlx=yes` on an empty cache named by MLX's variable and again on the cache it left: entries written, the same counts, nothing written by the second; the look's directory under the environment's `SIMPLE_PATH`, under the installation compiled in when it is unset or relative, and `none` with the reason where `mlx_kernels` is a file |
| `solve3D mlx=yes` on the real-data sets | by hand | every dense record on the GPU route, the memory rule in every record, the final resolution inside the CPU route's range (streptavidin's outcome is bimodal on both routes: a ten-seed range does not judge a rounding change) |

The tolerances the tests hold. The reference against the host: a row, a loss, a screen's loss and a residual
within 2e-6; changed draws at most 10 in 10,000 pairs plus two. The device against the reference: the drawn
losses' root mean square within 6e-4 nats (a loss times the particle's temperature), the draws within the
changed-draw rule, the pools, the refined pairs, their modes and rotations the same, a mode's loss within 4e-7 and
its width within 3e-3 pixels, the fitted losses' root mean square within 1e-4 nats and a fitted shift within 2e-5
pixels. The fill on the device against the fill on the stand-in: distances, assignments and extras within 2e-6,
refined shifts within 2e-5 pixels, widths within 3e-3 pixels. The CUDA reading against the Metal reading on the
host: 1e-5. With the key off every result is byte for byte the CPU route's. The fixtures' references are
transforms of point scatterers inside the mask: random rings hold angular orders no masked object has, which the
device leaves out by design.

Section 11 lists the tolerances of the particle's devices.

## 7. What was measured

*These are the tile route's measurements (the GPU route before `gpu_particle_flow.md`, removed since); the route of
sections 1 to 6 is measured in that plan's Progress and report.*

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

- Inside the fill's region the tile calls' gathering and packing loops run on the primary thread alone (the rows'
  device seconds rose by about a tenth for it).
- The CPU route's `setup_shiftrows` still allocates each thread's work for one particle's copies on the GPU route;
  it is never filled there.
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
- Under `mlx=auto` a distributed master that chose the GPU route hands its parts `yes`: a part whose device is
  refused at its node stops, and nothing reruns its particles on the CPU. On a queue whose parts run on other nodes
  than the master's, the master's look judges their nodes by its own.
- Every device sets the library's default device to the GPU at its making and puts the former one back at its
  kill, and the devices of a pass are killed in the order their lifetimes end, not in the reverse of their making.
  This is harmless while the default is the GPU throughout.

## 9. Not validated

- On CUDA the synthetic suites alone have run: the [qualification guide](../guides/blackwell_test_handoff.md)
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
  back), `describe`, `kill`. The factory is `simple_pftc_view_device_factory.f90`, the device
  `src/main/pftc/mlx/simple_pftc_view_device_mlx.f90`: the cost's kernel, a thread a shell and entry, which gathers
  the section with the host's 27-tap B-spline, turns the particle's sample by the shift and sums over the ring
  in float32 (for `eval` the host weights the shells by sigma2 and reduces in double), and the solves' kernel of
  the next point, which shares its sample text. The port also has `check_refs` and `solve`.
- *The calculator* holds `class(pftc_view_device), allocatable :: device`. `adopt_device` loads the references
  (after the reference volumes are read), `load_device_ptcls` a batch's particles, `eval_many` evaluates a set of
  poses on the device or, without one, on the team. A refusal after the route is taken falls back to the host
  with a warning under `mlx=auto` and stops under `mlx=yes`.
- *The lanes and the loop on the device.* `pftc_view_lane` holds one solve's box, start and seed;
  `fill_batch_views` begins the lanes on the team, `solve_view_lanes` hands them all to the device
  (`polarft_cont_calc%solve_many`, the port's `solve`), and the team ends them. The device runs a solve's whole
  loop in one kernel call (`simple_view_solve`): a threadgroup of 128 threads a solve; each round the threads sum
  their share of the ring samples of all shells (the cost kernel's own sample text) under the shell weights and
  meet at a barrier, thread 0 reduces with compensation, adds the shift prior and takes the step, and the next
  point's geometry reaches the threads through threadgroup memory; a solve leaves at its end. The step is the
  host solver's (`lm_state` with the box: the trial taken or refused, the damping and its growth, the three stops,
  the limit of eight refusals, the free coordinates) in float32. Its numeric floor and largest damping are
  float32's (epsilon squared, one over epsilon); the damping's floor keeps the host's number (1.5e-8 of the
  largest entry: with float32's own square root of epsilon a system of unequal scales was over-damped on its weak
  axes and three-state runs lost a fifth of their improved solves), and a Cholesky pivot is refused below 16
  float32 epsilons of the largest entry.
  A solve goes up as 31 numbers and its start's geometry and comes back as 44 numbers; nothing crosses between
  its rounds. The round-by-round loop (`eval_many` a round, the lane's own `lm_state`) remains for a calculator
  whose device failed, on the host's team, and is what the tests hold the device's solves against. The library is
  called from the primary thread outside parallel regions. Solves do not interact: a lane's result depends on no
  other lane, batch, thread or part.
- *Tests.* `test=gpu_route suite=continuous_view mlx=yes` requires a device with custom kernels. The fast suite
  `unit_pftc_align2D3D` also runs these comparisons where the device is available. The device's cost, gradient and
  matrix are within 1e-4 of the host's under the fixture's relative-error checks
  (measured 3e-7, 4e-6, 3e-7); a lane evaluated point by point by the host is the blocking solve bit for bit;
  the batch pipeline on the device commits the host's poses within 0.05 degrees, 0.01 pixels and 1e-3 of the
  score (measured 1.9e-5 degrees, 5e-7 pixels, 0); 96 solves run whole by the device end within the same three
  bounds of the host's lanes on the cost in double precision (measured 2.3e-2 degrees, 1.8e-3 pixels, 3e-7 of
  the cost), and not where another solve ends; on 96 ill-conditioned solves (references that fit no pose,
  every other one under a stiff shift prior) the device's mean gain on the start's cost is at least 0.99 of the
  host's and at most two end above the host's cost (measured 1.0000 and none); 2,500 solves, more than one
  kernel call takes, end as their first copies.
- *Budget and records.* The device checks the bank's dimensions, largest buffer and remaining budget before the
  calculator packs the host copy. The host allocation and device uploads return refusal through the route.
  The references are resident (281 MB a part on bgal at box 162, padding 2); a batch's
  particles are the tile's. The BENCH record adds the evaluations on the GPU, the most evaluations a solve of a
  batch took (summed over the batches, `view evaluation rounds`), the solves' wall seconds
  (`view evaluation wall seconds`) and the bytes of the fetched solutions (under `view cost sums`).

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

## 11. The particle on the device

On a pass whose table is matched on the device (`ptcl3D`, the polar calculator; `matcher_gpu_pass%l_match`) a
particle's raw image goes up once and nothing of its transforms comes back. A pass whose table the host fills (a
mode the matching device does not take, or a load refused under `mlx=auto`) prepares, records and inserts its
particles on the host (after a refused load from the pass's image buffer, not from cropped records): a host
table fed from transforms fetched back ended two FSC shells
lower on streptavidin in nine runs of nine, with the cause not found (`gpu_particle_flow.md`, Progress of Phase 3),
so no path fetches them. The pass's object holds the flow (`gpu_ptcl_flow`,
`src/main/strategies/search/simple_matcher_gpu_ptcls.f90`), which owns two devices behind ports and the arrays they
leave on the device.

- *The preparation* (port `src/main/image/simple_ptcl_prep_device.f90`, device
  `src/main/image/mlx/simple_ptcl_prep_device_mlx.f90`). A pass loads the boxes, the two masks' noise regions and
  the rings; a batch hands its raw images (4 bytes a pixel) and twelve numbers a particle (the shift, the transfer
  function's, the mask radius and which noise region). The device normalises by the noise region, transforms,
  crops and shifts (with the transfer function's sign under phase flipping), transforms back, applies the soft
  mask, pads twice, transforms and takes the polar samples with the host's 3 by 3 Kaiser-Bessel stencil, and makes
  the transfer function's magnitude on the rings. The host's stencil wraps at the last shell of the padded
  transform; the device follows it. It also makes the particle's *observation* for the reconstruction (the
  unshifted cropped image, tapered, transformed) and returns the particle's power a shell (4 bytes a shell), from
  which the calculator has its norms without the transform.
- *What a batch leaves there.* The transforms and transfer magnitudes of the batch in hand, for the matching device
  (a tile's terms are made from them by a kernel) and the view device (`load_held`). The calculator is then in its
  *held* state (`set_ptcls_held`): a host reader of a particle's transform stops with a message instead of reading
  zeros. The port's `fetch` serves the device's tests alone; a run's record shows zero `particle transforms`
  bytes.
- *The residual* of `objfun=euclid` is made where the committed pose was scored: at a grid rotation by the
  matching device (`residuals`: one thread a pose and shell), after a view solve by the view device (one more
  evaluation at the committed poses, the cost's first sum a shell). The host's `euclid_sigma2` takes the residual
  (`take_residual`). After a view solve the host route measures the residual at the nearest grid rotation, the
  device at the committed pose itself.
- *The insertion* (port `src/main/volume/simple_rec_insert_device.f90`, device
  `src/main/volume/mlx/simple_rec_insert_device_mlx.f90`). An accumulation opens with the lattice's geometry and
  the point group; poses go in twelve numbers each (`reconstructor%insert_poses`); the device gathers, voxel by
  voxel in blocks of 8 by 8 by 4, the planes that reach the voxel with the lattice's own windows and weights, so
  no thread adds to another's sum and a half is the same bytes in a second run. Of the point group the
  operators that map the lattice onto itself are applied to the finished half (`simple_rec_fold`), the others
  (the cosets' representatives) to the planes. The half comes down once (`reconstructor%add_device_accum`).
- *Kept observations.* A pass that reconstructs keeps each batch's observations on the device while the share has
  room beside the resident references and the work share (`prepare_batch`); they count as resident. The insertion
  takes kept observations where they are and prepares the others again from their images. What a pass kept is
  dropped at its end and at the next pass's load; a lane returns MLX's cache when its part is done, and a
  shared-memory pass returns it itself.
- *The reconstructions outside a matcher pass* (`reconstruct3D`, stage starts, final reconstructions:
  `rec3D_worker_exec`) make a flow of their own with its budget and traffic where the key asks (`new_alone`), and
  insert through the same calls with every observation prepared at the insertion; their bench record
  (`BENCH/REC3D_BENCH_PART<n>.txt`) holds the route, the budget and the traffic.
- *The CPU route's two savings.* The nearest reference direction of a pose comes from a table of the directions'
  normals (`closest_direction`, the same direction as the search it replaces, ties included). The operators of the
  point group that map the lattice onto itself are applied to the finished accumulators
  (`reconstructor%apply_lattice_ops`, asked for by `set_sym(..., .true.)`) instead of inserting every plane once an
  operator: results under c2, c4, d2, d4 and the cubic groups differ from the earlier insertion by float32
  rounding (the bounds of `test_lattice_operators`), c1 and the groups without such an operator are byte for byte.
  The host's symmetry matrices are off the lattice by up to 5.6e-7; the fold uses the exact permutation.

The tolerances, each frozen at about three times a measurement before the run it judged: the device's polar
transform against the reference in double precision 1e-5 (the last shell 4e-6), the observation 1.5e-6, the
transfer magnitude 1.5e-4 (a pixel whose transfer function is zero to rounding is compared without its sign), the
powers 4e-6; the insertion against the reference 2.5e-5 (the right-hand side) and 1.7e-5 (the weights), kept
observations against handed ones 1e-6; the residual at a grid pose 6e-7 and at a view pose 6.5e-7 against the
cost in double precision at the same pose (the host's nearest-rotation residual is off by up to 1.4e-2 between
grid rotations: the CPU route's own error, not the device's); a tile matched from held particles against the same
tile handed over 6.5e-5 nats in the drawn losses with the same draws, pools and pairs; the maps of a pass that
kept one batch of four against one that kept all 2.2e-6.
