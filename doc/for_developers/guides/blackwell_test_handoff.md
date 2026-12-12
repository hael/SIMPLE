# MLX qualification on M2 and Blackwell

Use the same SIMPLE source (including any handoff patch) and mlx-fortran revision on both machines. Run the synthetic tests first. They need no particle datasets. The runner saves the build configuration, SIMPLE revision, local changes, runtime MLX versions, device probe and each command’s output in a fresh directory. Keep this directory when a check fails.

## Metal and CUDA

Start at the repository root with a Release build configured with `USE_MLX=ON` and `BUILD_TESTS=ON`. Use the GPU allocation and the site's CUDA/cuDNN environment on Blackwell. For an existing configured `build/`, rebuild and install the handoff sources on each machine.

```bash
cmake --build build --parallel 8 && cmake --install build
```

On the M2 run

```bash
bash scripts/run_mlx_qualification.sh metal build
```

On Blackwell run

```bash
bash scripts/run_mlx_qualification.sh cuda build
```

The runner checks that the binary offers `suite=continuous_view`, verifies the selected backend and custom-kernel support, and runs the full `test=gpu_route mlx=yes` suite. That exercises the dense rows and joint screen, reprojection, continuous-view derivatives and committed poses, and the PCG phantom. A constrained reference-bank fixture exercises the refusal for each key. A second phantom must select the GPU with `mlx=auto`. The last test compares the production polar fill with its host control.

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

After both device runs pass, use paired `solve3D` runs on beta-galactosidase and streptavidin. Match the input, seed, part and thread counts on each machine. Start with one `mlx=no` / `mlx=yes` pair per dataset to check the routes in the BENCH records. For a performance or quality decision, repeat across matched seeds and compare whole-run wall time, the FSC 0.143 crossing, peak memory and bytes transferred per part. The M5 workflow measurements and dense matching acceptance criteria are in the [backend policy](../../policies/mlx_backend_policy.md).

## Previous Blackwell result

On 2026-12-11 the RTX PRO 5000 Blackwell passed the earlier CUDA suite on binary `f4976e71`. Its largest PCG relative map L2 difference was `1.5717e-6`. That phantom forced `mlx=yes`. The separate CPU-off build, automatic PCG routing, reprojection and the continuous-view kernel were outside that run. The workstation logs are under `/home/elmlundho/simple-blackwell.58bHgi`.
