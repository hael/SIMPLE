# Rounding in the Cartesian correlation gradient

The [Ubuntu 26.04 Release run at 930158a](https://github.com/hael/SIMPLE-Cryo/actions/runs/50443849731/job/155646205372)
failed one of 1,802 assertions in `unit_cart_align3D`. In `test_sp_kernels_oracle_step`
the maximum component of `H_dp^-1 (g_cc - g_oracle)` reached 1.062e-7 away from
the true pose and 3.043e-8 at the true pose. The Release ceiling is 1e-7 radians or pixels.
The reference gradient comes from Richardson differences of the independent double objective.

The cc kernel now sums 8 pixels at a time in float32 before combining the
partials in double. This bounds the length of the sums in both the power and
residual passes, including when the compiler adds the SIMD lanes serially.
The equations, gather, normalisation, solver, Euclidean block of 64, test
inputs and all thresholds stay as they were. The cc sweep checks production
against the 8-pixel kernel and still reports 64, 256, 1024 and the full band.

## Reduction order

In temporary builds of the calculator and its tester on macOS arm64 with
GNU Fortran 16.2 at `-O3`, repeat the oracle test for seeds 20261130 through
20261149. Preserve the random draws for both objectives. For each cc case
evaluate the same slot, pose and oracle at each block length. There are 360
cc cases per row, covering three noise levels, two bands and three poses.
The table gives the largest absolute step component error in radians or pixels.

| Reduction in the two cc passes | 64 | 32 | 16 | 8 |
|---|---:|---:|---:|---:|
| Native | 7.270e-8 | 9.484e-8 | 7.654e-8 | 8.124e-8 |
| FMA contraction off for the calculator and tester | 1.066e-7 | 8.378e-8 | 7.514e-8 | 7.611e-8 |
| Serial sums | 1.404e-7 | 1.215e-7 | 1.302e-7 | 9.271e-8 |
| Eight explicit lanes | 1.011e-7 | 8.348e-8 | 1.050e-7 | 8.817e-8 |
| Sixteen explicit lanes | 8.663e-8 | 1.011e-7 | 1.129e-7 | 8.817e-8 |

The serial diagnostic omits the two SIMD directives. The explicit lanes take
successive pixels round-robin, then sum the lanes in order. These are local
rounding experiments. They do not establish the runner's instruction sequence.
Eight was the largest tested block that met the existing ceiling in every row.
The change trades more frequent double combinations for a shorter float32 sum.

## Controls

- Applying `cartesian_cc_block_negative.patch` to a scratch copy routes the cc
  entry through the former 64-pixel block while retaining the tests. The
  calculator fails its production dispatch check (312 of 313 pass).
- With contraction disabled, seed 20261149 at noise level 4, including DC,
  pose 2, gave 1.066e-7 at 64 and 6.766e-8 at 8. The oracle assertion failed
  with the old dispatch and passed on all 20 seeds with the new one.
- A separate native run on seeds 20267001 through 20267020 passed all 780
  checks in the repeated oracle test. The maximum cc step error was 9.103e-8.
  The 64-pixel comparison reached 1.0014e-7 on seed 20267007, noise level 4,
  including DC, pose 3.

## macOS arm64 Release checks

The first fast gate passed 15 of 15. The original cc fixture measured
1.331e-8 at the truth and 5.599e-8 away. The maximum cc LM ratio error
was 0.005689 against the 0.025 margin, with zero changed decisions.

The one-thread `cont_refine3D_bench` comparison uses 500 particles,
`seed_offset=0`, separately for each objective. The baseline was the saved
installation built before the commit of the Pixi fixes (embedded revision
84819d59), the candidate the binaries from the fast gate at 930158a with
the cc change. For Euclidean refinement the `metrics.tsv` files and both
500-row `print_project_field oritype=ptcl3D` dumps were byte-identical.

All 500 cc solves in each regime were accepted, with zero invalid numerics
and 500 particles in the truth basin. The only changed cc metric was the
local median shift error, from 0.02860796 to 0.02860797 Å. Work counts
matched the baseline in each case. No timing comparison was made under
controlled load.

| Regime | Objective | LM iterations | Calculator passes | Pixel evaluations |
|---|---|---:|---:|---:|
| Local | cc | 1,986 | 1,992 | 24,445,824 |
| Capture | cc | 2,988 | 2,998 | 5,192,536 |
| Local | euclid | 1,979 | 1,983 | 24,335,376 |
| Capture | euclid | 3,044 | 3,048 | 5,279,136 |

The installed `unit_cart_align3D` passed 1,432 of 1,432 in both orders.
The manual `simulated_workflow suite=1jxy` passed its 6 Å truth FSC=0.143
gate at 4.09 Å in shared memory and 4.16 Å with two workers. The pair-pose
fraction within 5° was 0.494 and 0.974 respectively. This fixture reports
that diagnostic separately from its map gate.

The patched Ubuntu job, `lib_cart_align3D` and `cont_refine3D_1jxy` remain
unverified. The simulation above is a separate workflow.
