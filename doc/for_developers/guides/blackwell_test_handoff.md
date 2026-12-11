# Blackwell test handoff for Claude

Validate SIMPLE commit `b4262ec61` (or a descendant) on x86 Linux. Report two
separate results: **CPU with MLX compiled out** and **MLX running on CUDA**.
A successful compile is not a runtime test, and `mlx=auto` can pass by falling
back to CPU. The first CUDA result we want is the PCG phantom's worst map error.

Do not change source, tolerances, or an existing build. Do not commit or push.
Use the site's GPU allocation and CUDA/cuDNN environment for the CUDA run.
Skip benchmarks, large boxes and real data on this first visit.

## 2026-12-11 Blackwell run

- **CUDA-ON — PASS.** The workstation report records exit 0 for all 11 commands
  in sections 1 and 2B on the NVIDIA RTX PRO 5000 Blackwell. The tested
  binaries reported commit `f4976e71`. The checkout was at `daa1d711c`.
- **PCG map error.** The largest map relative L2 difference was `1.5717E-06`
  in each of `pcg-required`, `gpu-required` and `gpu-auto`, below the strict
  `6e-6` limit.
- **Automatic routing.** The node selected the GPU with `mlx=auto`. The PCG
  phantom still printed `PCG COMPUTE ROUTE GPU (mlx=yes)`, so automatic
  route selection for reconstruction remains unverified.
- **CPU-OFF — NOT RUN.** Only the MLX-enabled build was available. Section 2A
  requires a separate `USE_MLX=OFF` build with tests.

The per-step logs and `status.tsv` are on the workstation under
`/home/elmlundho/simple-blackwell.58bHgi`.

## 1. Identify the build

Run these Bash blocks in the same shell, starting at the SIMPLE repository root.
Set `B` to the absolute path of the existing build with tests. If both builds are
available, repeat the setup in a fresh shell for the second one; keep the logs separate.

```bash
set -euo pipefail
S=$(pwd -P)
B="$S/build"                      # change if this is not the build under test
V=$(mktemp -d "$HOME/simple-blackwell.XXXXXX")
printf 'Report directory: %s\n' "$V"
run() {
    local name=$1 rc
    shift
    printf '%q ' "$@" > "$V/$name.command"
    printf '\n' >> "$V/$name.command"
    if "$@" 2>&1 | tee "$V/$name.log"; then rc=0; else rc=$?; fi
    printf '%s\t%s\n' "$name" "$rc" >> "$V/status.tsv"
    return "$rc"
}
run commit git rev-parse HEAD
run revision-check git merge-base --is-ancestor b4262ec61 HEAD
run host uname -sm
run build-mode grep '^USE_MLX:BOOL=' "$B/CMakeCache.txt"
export SIMPLE_PATH="$B" PATH="$B/bin:$PATH"
mkdir "$V/work"
cd "$V/work"
```

Follow **only** the section matching `build-mode.log`. If the other configuration
is unavailable, mark it **not run**; do not reconfigure this build in place.

## 2A. MLX OFF: x86 CPU regression

```bash
run fast "$S/scripts/run_fast_gate.sh" "$B"
run cpu-rec ctest --test-dir "$B" --stop-on-failure --output-on-failure \
    --no-tests=error -R '^(lib_reconstruction|rec3D_solve|rec3D_frac_update)$'
```

Confirm all three named reconstruction entries ran and passed. A fast-gate
time-budget warning is not an assertion failure. This build cannot validate CUDA.

## 2B. MLX ON: CUDA correctness

```bash
unset MLX_ENABLE_TF32
run card nvidia-smi
run loader ldd "$B/bin/simple_exec"
run info "$B/bin/simple_exec" prg=info_machine
```

**Pause before running tests.** Check for unresolved libraries, then verify that
`info.log` identifies CUDA and the expected card, reports nonzero GPU memory
and says the GPU is usable with custom kernels. If not, stop and report the
probe output; do not substitute an `auto` pass. Record the reported matrix
product precision rather than assuming it from the environment.

```bash
T="$B/bin/simple_test_exec"
run pcg-required "$T" test=gpu_route suite=pcg_reconstruction mlx=yes
run pcg-auto     "$T" test=gpu_route suite=pcg_reconstruction mlx=auto
run gpu-required "$T" test=gpu_route mlx=yes
run gpu-auto     "$T" test=gpu_route mlx=auto
run polar        "$T" test=lib_polar_matching
```

The focused test checks both half-maps used the GPU for the base solve and ML
replay. It compares ten map products with CPU and prints `largest map relative
L2 difference:`. The limit is **strictly below 6e-6**; Metal measured
`1.8964e-6`, a reference, not a CUDA target. The full required suite also runs
the polar device kernels. In the updated auto phantom, check the production line for
`PCG COMPUTE ROUTE GPU (mlx=auto)`, or record its CPU fallback and reason.
Earlier versions of the PCG phantom always requested `mlx=yes`.

## 3. Report back, including failures

Stop at the first failed command or unmet preflight check. Keep the whole
printed report directory, including any retained fixture under `work/`. For a
CTest failure, also keep `$B/Testing/Temporary/LastTest.log` before rerunning.
Do not rerun over the evidence or loosen a tolerance. Send the maintainer the
following summary and attach the logs if the directory is not shared:

```text
Commit / build path / USE_MLX:
Host architecture / GPU model and memory / driver / CUDA toolkit (if known):
CPU-OFF result: PASS | FAIL | NOT RUN (why)
CUDA-ON result: PASS | FAIL | NOT RUN (why)
Steps run and pass/fail counts; steps not run:
PCG largest map relative L2 difference: value | not reached
First failure: exact command, working directory, exit code or failed preflight check
Evidence: first failing assertion or loader/CUDA error verbatim, with nearby output
If numerical: failed map name(s), expected limit and observed error(s) if printed
If routing: requested route, observed route and reason from info/test diagnostics
Report directory / attached logs / retained fixture paths:
```
