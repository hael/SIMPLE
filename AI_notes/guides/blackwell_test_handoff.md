# MLX qualification on M2 and Blackwell

Use the same SIMPLE source (including any handoff patch) and mlx-fortran revision on both machines. Run the synthetic tests first. They need no particle datasets. The runner saves the build configuration, SIMPLE revision, local changes, runtime MLX versions, device probe and each command’s output in a fresh directory. Keep this directory when a check fails.

## Metal and CUDA

Start at the repository root with a Release build configured with `USE_MLX=ON` and `BUILD_TESTS=ON`. Use the GPU allocation and the site's CUDA/cuDNN environment on Blackwell. For an existing configured `build/`, configure again, then rebuild and install the handoff sources on each machine. The configure moves the build's clone of mlx-fortran to the head of its main; a build alone keeps the clone it has, and SIMPLE sources that need a newer mlx-fortran then fail to compile (the kernel cache needs `4a9bd99` or later, and its first configure rebuilds the build's own MLX once, minutes). Leave `MLXC_ROOT` unset, or let it name an MLX built by the current recipe: an older MLX keeps no kernels on disk and the runner's `kernel-cache-empty` step fails.

```bash
cmake -S . -B build && cmake --build build --parallel 8 && cmake --install build
```

On the M2 run

```bash
bash scripts/run_mlx_qualification.sh metal build
```

On Blackwell run

```bash
bash scripts/run_mlx_qualification.sh cuda build
```

The runner checks that the binary offers `suite=continuous_view`, verifies the selected backend and custom-kernel support, and runs the full `test=gpu_route mlx=yes` suite. That exercises the dense rows and joint screen, reprojection, continuous-view derivatives and committed poses, and the PCG phantom. A constrained reference-bank fixture exercises the refusal for each key. A second phantom must select the GPU with `mlx=auto`. The last test compares the production polar fill with its host control. On CUDA the runner then checks the cache of compiled kernels (steps `kernel-cache-*`): the full suite on an empty scratch cache named by `MLX_PTX_CACHE_DIR` and again on the cache it left, which must give the same counts and write nothing, and the directory the look names for a scratch `SIMPLE_PATH`, for an unset or relative one (the build's own `mlx_kernels`) and for one whose `mlx_kernels` is a file (`none`, with the reason). On Metal it checks that no kernel cache is described.

Compare `info/output.log` for the SIMPLE and mlx-fortran revisions, MLX and mlx-c versions, and GPU model and memory. In `gpu-required/output.log` retain the largest differences for cost, gradient and matrix (each at most `1e-4`), committed angles, shifts and score (at most `0.05°`, `0.01` pixels and `1e-3`), and the largest PCG relative map L2 difference (strictly below `6e-6`). These limits apply on both backends. The suite also checks the state and half assignments exposed by its fixtures. A failed check identifies the command and log to inspect.

To isolate the new view kernel on either GPU, run the following from a fresh scratch directory, with `SIMPLE_PATH` pointing to the installed prefix and the build's executables on `PATH`.

```bash
simple_test_exec test=gpu_route suite=continuous_view mlx=yes
```

## Linux CPU regression

On Blackwell use a separate Release build directory for the MLX-off regression. If it already exists, keep the site's compiler and dependency settings. These commands create a separate build and install prefix when starting from scratch.

```bash
cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON \
    -DUSE_MLX=OFF -DUSE_GTK=OFF -DCMAKE_INSTALL_PREFIX="$PWD/build-cpu"
cmake --build build-cpu --parallel 8 && cmake --install build-cpu
bash scripts/run_mlx_qualification.sh cpu build-cpu
```

This runs the fast gate, `lib_reconstruction`, `rec3D_solve`, `rec3D_frac_update`, and the `mlx=auto` phantom on CPU. Report any unavailable configuration alongside the completed ones.

## Real-data follow-up

After both device runs pass, use paired `solve3D` runs on beta-galactosidase and streptavidin. Match the input, seed, part and thread counts on each machine. Start with one `mlx=no` / `mlx=yes` pair per dataset to check the routes in the BENCH records. For a performance or quality decision, repeat across matched seeds and compare whole-run wall time, the FSC 0.143 crossing, peak memory and bytes transferred per part. The M5 workflow measurements and dense matching acceptance criteria are in the [backend policy](../policies/mlx_backend_policy.md).

## The particle flow on CUDA (after `gpu_particle_flow`, not yet run)

The run of 2026-12-16 to 18 put a particle's whole pass on the device and was built and measured on Metal alone.
Every kernel has one text for both back ends; on the Mac each text passed clang's CUDA front end and ran on the
CPU against its Metal reading (`scripts/mlx_cuda_text.py`, 31 kernels, 38 unit cases). Nothing of it has run on
an NVIDIA card. On the Blackwell host, in this order:

1. Build as above and run `bash scripts/run_mlx_qualification.sh cuda build`. `test=gpu_route mlx=yes` now also
   holds the suites `polar matching device`, `particle preparation`, `insertion device`, the view solves on the
   device and the pass whose kept observations do not fit. Retain from its log, beside the numbers above: the
   device's stages against the double-precision reference (the drawn losses' root mean square at most 6e-4 nats,
   fitted shifts within 2e-5 pixels), the preparation (polar transform 1e-5, observation 1.5e-6), the insertion
   (2.5e-5 and 1.7e-5), the residuals (6e-7 and 6.5e-7), the solves against the host's (0.05 degrees, 0.01
   pixels, 1e-3 of the cost; the ill-conditioned set's gain at least 0.99 of the host's). The bounds were frozen
   on Metal: a miss on CUDA is reported with its number, not widened.
2. `simple_test_exec test=lib_polar_matching mlx=yes` (the stages over one to three states, cropped and not, rings
   of 224 to 2,040 rotations, and the fill on the device against the stand-in at one thread and a team).
3. The runner's `cuda-texts*` steps where the host has a clang.
4. One `mlx=no` / `mlx=yes` pair of `solve3D` on beta-galactosidase and on streptavidin (`nparts=3 ncunits=3
   nthr=10`). In every part's BENCH record: the route is the GPU's, `match3D GPU bytes fetched, particle
   transforms` is 0, and MLX's peak less the resident bytes is within `match3D GPU work share (bytes)`. Then walls
   and the final FSC check against the CPU-only run of the same build, over matched seeds before any claim.
5. What is tuned to the M5 and is a number of a device, to look at once it runs: the chunks in flight and their
   size in the matching and preparation devices, `SOLVE_THREADS` (128) of the view solves, the insertion's chunk
   of 512 poses.

## Results

On 2026-12-12 the three configurations passed with MLX `0.32.4`, mlx-c `0.8.0` and mlx-fortran `f0c2ac227fda`: Metal on the M2 Ultra at `a685aafb`, and CUDA and the MLX-off build on the Blackwell workstation (RTX PRO 5000, 47.8 GiB, driver 580.105.08, CUDA 13.0) at `adc24812`. The two revisions differ only in `scripts/run_fast_gate.sh` and `scripts/profile_build.sh`.

| Check | Metal (M2 Ultra) | CUDA (Blackwell) |
| --- | --- | --- |
| `test=gpu_route mlx=yes` | 8 groups, 1,998 assertions | 8 groups, 1,998 assertions |
| View cost, gradient, matrix against the host (limit `1e-4`) | `3.20e-7`, `4.45e-6`, `3.09e-7` | passed, values not reported |
| Committed angles, shifts, score | `2.29e-5°`, `2.38e-7` pixels, `0` | `1.53e-5°`, `2.38e-7` pixels, `0` |
| PCG phantom under `mlx=auto` | GPU route, 42 assertions | GPU route, 42 assertions |
| Largest PCG relative map L2 difference (limit `6e-6`) | `1.8964e-6` | `1.5717e-6` |
| `test=lib_polar_matching` | 91 assertions | 91 assertions |

The MLX-off build on the workstation passed the fast gate (15 of 15), `lib_reconstruction`, `rec3D_solve` and `rec3D_frac_update`, and its phantom took the CPU route (24 assertions, map difference `0`).

A passing continuous-view suite prints two warnings, twice each, on either backend: 12 particles without a valid neighbourhood candidate and 1 particle without a temperature. Both are fixture cases counted on the host (every particle of the empty-cone case, and its zero-power particle), not a difference between the backends.

The M5 Ultra passed the Metal mode the same day at `e58eae11` (two commits later; 2,082 assertions, view cost, gradient and matrix `2.83e-7`, `3.60e-6`, `3.14e-7`, committed angles and shifts `1.53e-5°` and `2.38e-7` pixels, PCG `1.6083e-6`) and printed the same two warnings with the same counts.

The same binary has not been loaded on a node without a driver.

### CUDA real-data pairs on bgal and strep (2026-12-14)

The pairs ran on the Blackwell workstation at `6e93c10a2` with the same MLX versions as above. Each run started from a fresh copy of its selection, with `SIMPLE_SEED=1 nparts=3 nthr=10 memreport=yes` and `pgrp=d2 pgrp_start=c1`:

- bgal: 5,513 particles, box 256, 1.275 Å, `nsample=1500 mskdiam=180`.
- strep: `streptav5/5_selection`, 11,402 particles, box 128, 1.072 Å, `nsample=5000 mskdiam=85`. This is not the M5's 6,821-particle set, so its numbers do not compare with the M5's.

Within each pair the runs went one after the other on an otherwise idle machine, GPU route first, with `nvidia-smi` logged every 5 s. The run directories are under `~/cache/blackwell_1/` on that host.

| | bgal `mlx=no` | bgal `mlx=yes` | strep `mlx=no` | strep `mlx=yes` |
| --- | --- | --- | --- | --- |
| Whole run, s | 937 | 1047 | 746 | 1033 |
| Dense `refine=prob` iterations, master wall, median / sum, s | 5.02 / 349 | 14.31 / 584 | 7.33 / 519 | 15.85 / 765 |
| A part's table fill over the dense iterations, s | 96–109 | 64–70 | 355–372 | 202–207 |
| A part's GPU start-up over the run, s | | 449 | | 485–487 |
| Final reconstruction, s | 50 | 35 | 23 | 6 |
| Final FSC 0.143 (corrected), Å | 3.71 (3.44) | 3.71 (3.40) | 3.12 (2.74) | 3.12 (2.74) |
| A part's peak resident set, GiB | 1.9 | 3.7 | 1.4 | 2.7 |
| Card memory, peak for the node / for one process, MiB | | 17,632 / 11,364 | | 18,349 / 5,822 |

bgal ran 35 dense iterations and strep 41. The BENCH records report the expected routes in every iteration: CPU under `mlx=no`; under `mlx=yes`, GPU for reprojection, PCG and the dense table, and CPU for passes without a GPU route. The maps agree. On the card the table fill takes 35 to 44 % less time and the final reconstruction 30 to 74 % less.

The GPU route still loses overall because of start-up, which every iteration repeats in a new worker process. In a dense iteration each part spends about 1.8 s looking at the GPU and about 8.5 s in `load_refs`, which compiles and runs each kernel once: 10.3 s together on both sets. In a `prob_neigh` iteration with the GPU on, it spends about 3.2 s. MLX's CUDA backend compiles custom kernels with NVRTC and passes `use_disk_cache=false` for them (`mlx/backend/cuda/custom_kernel.cpp`), so nothing is reused across processes. The run's PTX cache directory stayed empty. Metal compiles the same kernels in well under a second. Removing the compile, by caching kernels on disk or shipping precompiled ones, is untested. Persistent workers would remove both start-up costs.

### The kernel cache (2026-12-14)

The pairs above predate the kernel cache. SIMPLE now names a directory for MLX's compiled kernels, `<SIMPLE_PATH>/mlx_kernels` (`AI_notes/policies/mlx_backend_policy.md`, section 3; mlx-fortran `4a9bd99` or later), so the compile is paid once a kernel instead of in every part and iteration. On a second Blackwell host (the same card and driver; strep with that host's 6,746-particle selection, so its numbers do not compare with the table above) a dense part's start-up fell from 10.4 s to 0.7 s and the `mlx=yes` run from 913 and 934 s to 573 s, against 819 s for `mlx=no` ([report](../notes/planned/mlx_kernel_disk_cache_report.md)). One seed and one host.

To repeat a pair with the cache: configure, build and install as above, pass `bash scripts/run_mlx_qualification.sh cuda build` (its `kernel-cache-*` steps), then run the `mlx=yes` control twice, the first after emptying `<SIMPLE_PATH>/mlx_kernels` and the second on what the first left. Record beside the pair: the whole run, the dense iterations' master wall, the parts' `GPU start-up, device (s)` and `GPU start-up, look at the GPU (s)`, the final FSC, the `kernel cache` line of `simple_exec prg=info_machine` and the number of files in the directory after each run. The second run should write none, and its dense parts' device step should be well under a second. Compare iterations within a stage (the same refine mode, number of references and `kto`): the runs do not spend the same number of iterations in each stage.
