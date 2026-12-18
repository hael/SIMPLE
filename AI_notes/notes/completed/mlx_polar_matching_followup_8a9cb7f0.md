# SIMPLE MLX polar matching — follow-up code review

**Reviewed 9 December 2026.** The checkout advanced from `794c03e63` to `8a9cb7f031435f46d3c85176290ba096773033ae`. This review follows the ten findings from the first GPU port review through the fixes in `e5ea58516` and the source at the new head.

**Recommendation.** Keep the GPU scorer opt-in pending a fix to tile sizing. The revised code correctly handles a Metal kernel compilation failure, and its dense scores agree closely with the CPU on the benchmark. However, the production device still admits tiles whose measured peak exceeds the per-worker budget. Its new ownership check can also accept a tile from a destroyed device.

## Status of the original findings

| Original finding | Result at the reviewed head |
| --- | --- |
| 1. Automatic fallback on kernel compilation failure | **Verified on Metal.** An isolated build with an invalid identifier in the production draw shader exercised an actual compiler refusal. An optional device logged the compiler diagnostic, dropped the device, and continued on the CPU. A required device reported the same diagnostic and exited with status 1. |
| 2. NVIDIA memory capacity | **Corrected in source.** The probe now tries the CUDA `total_memory` key when `memory_size` is unavailable. NVIDIA execution remains unverified here. [Device probe](../../../src/main/mlx/simple_gpu_device.f90#L222) |
| 3. Per-worker tile budget | **Open.** Admitted tiles exceeded 64 MiB in fresh Metal processes. At a larger shape, the fixed inner tile forced CPU fallback. See the measurements below. |
| 4. Nonfinite posterior distances | **Corrected for the GPU and CPU block draw.** The scalar CPU scoring API still returns a different row minimum for invalid inputs. |
| 5. CUDA C++ runtime selection | **Partial.** Ordinary versioned filenames compare correctly. When the filename is ambiguous, CMake still selects the CUDA host compiler’s runtime without establishing compatibility. |
| 6. Tile ownership and lifetime | **Partial.** The fix distinguishes two live devices and retains a stamp across reuse of one calculator. A fresh device can recognize a retired device’s tile. |
| 7. Scoring inactive reference tiles | **Corrected for scoring and download.** Unrequested reference tiles are skipped. The sparse fixture checks output identity and reduced fetched bytes. Variate uploads and host gather buffers still use the full padded reference range. [Tile selection](../../../src/main/pftc/mlx/simple_pftc_tile_mlx.f90#L89) · [Sparse fixture](../../../src/main/pftc/simple_polarft_mlx_tester.f90#L460) |
| 8. Route-specific scratch storage | **CPU regression corrected.** The CPU fill again consumes block-local minima. The GPU fill sizes its host scratch to the device’s maximum capacity even for a short batch. |
| 9. Scientific outputs of a real fill | **Improved.** The test now compares identities and numerical values. A finite value compared with infinity can still pass, and the Metal fixtures produced no extra poses to compare. |
| 10. Renamed Fortran imports | **Corrected.** The checker examines the exported name after `=>` and includes a renamed-import fixture. [Import checker](../../../scripts/checks/mlx_seam.py#L183) |

## Findings

### P1 — Accepted tiles exceed the configured memory budget

I exercised the production MLX device through its Fortran interface with six references, nine shells, one particle half, and the 64 MiB budget produced by an 8 GiB device shared by two workers. Each row below used a fresh process on the M3 Pro. For every accepted shape, submission used the particle count returned by `tile_capacity()`. Peak bytes are SIMPLE’s own MLX peak less resident reference bytes, the metric used by its acceptance test.

| Half-turn bins (`pftsz`) | Advertised particle capacity | Measured peak above references | Budget |
| ---: | ---: | ---: | ---: |
| 32 | 4,096 | 85,491,516 B | 67,108,864 B |
| 64 | 576 | 82,051,764 B | 67,108,864 B |
| 72 | 64 | 84,467,476 B | 67,108,864 B |
| 96 | Load refused | Estimate of 88,828,416 B for one tile | 67,108,864 B |

At 72 bins even **one** 64-particle engine tile exceeded the cap. The repository’s small-budget success case reported a capacity of 4,096 and scored only 90 particles in one half. The other half of that test asserts refusal. Size the inner tile and batch using a bound that covers actual backend workspace, and test the full returned capacity across FFT shapes. Shrinking the inner tile would also preserve the design decision that the budget changes tile size while the requested route remains available. [Capacity calculation](../../../src/main/pftc/mlx/simple_pftc_device_mlx.f90#L168) · [Workspace estimate](../../../src/main/pftc/mlx/simple_pftc_rows_mlx.f90#L327) · [Small-budget fixture](../../../src/main/pftc/simple_polarft_mlx_tester.f90#L513) · [Memory policy](../planned/mlx_backend_polar_matching.md#L546)

### P2 — The job-wide partition count can disable a GPU on a multi-node run

The matcher divides the current card’s capacity by `params%nparts`, the partition count for the entire distributed job. For example, twelve partitions on twelve separate 48 GiB GPUs with one worker each give every worker a computed share of zero after the 4 GiB reserve. Each gets a 64 MiB tile budget. The 96-bin case above then falls back under `auto` or stops under `yes`, although each worker has a whole card. Use the number of concurrent workers sharing the selected device. This is a source-level consequence of the new load refusal. [Matcher budget setup](../../../src/main/strategies/search/simple_matcher_ptcl_batch.f90#L65) · [Budget formula](../../../src/main/mlx/simple_gpu_budget.f90#L53)

### P2 — A stale tile can pass ownership checks after the allocator reuses an address

The Metal implementation checks ownership with `associated(tile_refs, device_refs)`. Teardown deallocates that target, leaving the tile’s pointer association undefined. A new calculator also starts its reference stamp at 1. In a Metal device-lifecycle probe, a replacement device reported ownership of its predecessor’s retired generation-1 tile in **19 of 20** attempts. The probe only asked the ownership question. A stable lifetime identity that survives until outstanding tiles are released would let the guard reject retired tiles before consulting their device pointers. Exercise the real backend with a fresh calculator as well as the existing host-stand-in case that reuses one calculator. [Owner comparison](../../../src/main/pftc/mlx/simple_pftc_tile_mlx.f90#L62) · [Target deallocation](../../../src/main/pftc/mlx/simple_pftc_device_mlx.f90#L220) · [Submission guard](../../../src/main/pftc/simple_polarft_tiles.f90#L45)

### P2 — Scalar and block CPU scoring still disagree on invalid row minima

Using the committed fixture’s NaN particle, I compared `gen_posterior_val` with `score_block_posterior` for six references. The scalar API returned NaN for all six minima. The block API returned the expected float32 invalid sentinel for all six. Both scalar procedures still use unmasked `minval`. The 2D and neighbourhood scoring paths request this minimum for shift refinement. Apply one finite-minimum rule across the scalar, banked, and block paths and test them on the same invalid row. [Scalar minimum](../../../src/main/pftc/simple_polarft_corr.f90#L668) · [Banked minimum](../../../src/main/pftc/simple_polarft_corr.f90#L687) · [Block minimum](../../../src/main/pftc/simple_polarft_block.f90#L169) · [Neighbourhood consumer](../../../src/main/strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90#L1897)

### P2 — The fill comparator can report zero error for a finite value versus infinity

I called `fill_results_closeness` with matching pose identities and changed a distance and an assignment value from 1 to positive infinity. In the Release build, both reported errors were zero and the tolerance check passed. The relative-error formula computes infinity divided by infinity, and the maximum reduction can discard the resulting NaN. Classify finite values and invalid sentinels explicitly before computing relative error. Also use a fixture with at least one nonzero extra-pose weight. The one- and two-state Metal runs both inserted exactly one pose per particle with all weight on the assigned pose, so their extra-pose checks compared empty slots. [Relative-error calculation](../../../src/main/commanders/test/simple_polar_matching_bench.f90#L2297) · [Fill assertions](../../../src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90#L83)

### P2 — Host scratch can grow when the particle batch is small

The tile fill passes the device’s full capacity to `new_work`, which allocates one minimum per active reference per capacity slot. In the benchmark the reported capacity was 4,096, but each half held 128 particles. At 1,000 references that requests 16,384,000 bytes for minima where 512,000 suffice. The previous whole-batch allocation used 1,024,000 bytes for this input. Cap the workspace at the largest half actually submitted. The common constructor also still allocates the per-thread shifted-particle seed bank on a single-state shift-map run, where the map seed path bypasses it. [Tile scratch request](../../../src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90#L45) · [Workspace allocation](../../../src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90#L297) · [Seed bank](../../../src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90#L231)

### P2 — An ambiguous runtime filename still selects an unverified libstdc++

I ran the exact CMake selection block with representative resolved filenames. Host `6.0.31` versus SIMPLE `6.0.34` kept SIMPLE’s runtime, and host `6.0.35` selected the host runtime. Host `libstdc++.so.6` versus SIMPLE `libstdc++.so.6.0.34` selected the host runtime solely because its version could not be parsed. If it lacks a required `GLIBCXX` version, the executable can still fail at startup. Verify provided and required ELF symbol versions in the ambiguous case and exercise the installed binary on a mixed-toolchain CUDA node. These checks exercised the CMake decision only. [Selection and warning](../../../cmake/MLXF.cmake#L253) · [Link options](../../../cmake/MLXF.cmake#L353)

### P2 — The new kernel trial still has unchecked allocations

The shader compiler refusal propagates correctly. After the reference upload, `prove` allocates the packed host array without `stat=` and uploads it with `mlx_from`. In mlx-fortran that entry point stops on an allocation refusal. A worker under memory pressure can exit before `load_refs` gets the status needed to fall back. Use checked staging allocations and `mlx_from_checked` on this path, as the resident reference upload already does. This path was inspected in source. [Trial inputs](../../../src/main/pftc/mlx/simple_pftc_rows_mlx.f90#L232) · [Checked reference upload](../../../src/main/pftc/mlx/simple_pftc_refs_mlx.f90#L92)

### P3 — Optional GPU tests use a weaker capability check than the matcher

The production matcher requires both a usable GPU and working custom kernels. The GPU fixture helper and the nightly fill check only `is_usable()`. On a machine that can multiply matrices but cannot compile custom kernels, the supported production `auto` path takes the CPU, while the tests still try to run GPU-only assertions. Use the same capability decision in the optional fixtures and keep the required-GPU suite’s failure diagnostic. [Production decision](../../../src/main/strategies/search/simple_matcher_ptcl_batch.f90#L63) · [Device fixture](../../../src/main/pftc/simple_polarft_mlx_tester.f90#L307) · [Nightly fill](../../../src/main/strategies/search/probabilistic/simple_eul_prob_fill_tester.f90#L59)

## Validation

| Check | Observed result |
| --- | --- |
| Metal Release, required GPU route | 134/134 assertions passed on an Apple M3 Pro, MLX 0.32.4, mlx-fortran `c7f3058`. |
| Metal Release, full polar-matching fill | 58/58 assertions passed. Largest reported differences were 8.22 × 10⁻⁸ for a row distance and 8.20 × 10⁻⁸ for an assignment value. |
| Forced draw-shader compilation failure | Optional device returned to CPU with the Metal diagnostic. Required device exited 1 with the diagnostic. |
| Dense scoring, one state, 1,000 references × 256 particles | Four-thread CPU 2.3416 µs/pair, Metal 1.4387 µs/pair, **1.63×**. Maximum reported relative difference 1.60 × 10⁻⁷. Changed in-plane draws were 86 against 75 in the host control. Repeatability and tile independence passed. These are scoring-stage timings. |
| macOS Release with MLX enabled | Build passed. All 15 fast-gate suites passed in 17.01 s. |
| macOS Debug with MLX disabled | Build passed. All 15 fast-gate suites passed in 54.60 s. |

NVIDIA execution, installed mixed-GCC loader behavior, and the x86 Linux CPU gate remain unverified in this review.
