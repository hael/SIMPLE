#!/usr/bin/env bash
# Run the existing SIMPLE correctness suites on one Metal, CUDA or MLX-off build.
set -euo pipefail
if [[ $# != 2 || ! $1 =~ ^(metal|cuda|cpu)$ ]]; then
    echo 'Usage: bash scripts/run_mlx_qualification.sh metal|cuda|cpu BUILD_DIRECTORY' >&2
    exit 2
fi
mode=$1
build=$(cd "$2" && pwd -P)
root=$(cd "$(dirname "$0")/.." && pwd -P)
report=$(mktemp -d "${TMPDIR:-/tmp}/simple-mlx-${mode}.XXXXXX")
printf 'Report directory: %s\n' "$report"
run() {
    local name=$1 rc=0
    shift
    mkdir "$report/$name"
    printf '%q ' "$@" > "$report/$name/command"
    (cd "$report/$name" && "$@") > "$report/$name/output.log" 2>&1 || rc=$?
    printf '%s\t%d\n' "$name" "$rc" | tee -a "$report/status.tsv"
    if (( rc != 0 )); then tail -40 "$report/$name/output.log" >&2; fi
    return "$rc"
}
require_line() {
    if ! grep -Eq "$2" "$report/$1/output.log"; then
        printf 'Missing %s in %s/%s/output.log\n' "$2" "$report" "$1" | tee -a "$report/status.tsv" >&2
        return 1
    fi
}
require_text() {
    if ! grep -Fq -- "$2" "$report/$1/output.log"; then
        printf 'Missing %s in %s/%s/output.log\n' "$2" "$report" "$1" | tee -a "$report/status.tsv" >&2
        return 1
    fi
}
fail() {
    printf '%s\n' "$1" | tee -a "$report/status.tsv" >&2
    exit 1
}
# CUDA's cache of compiled kernels. The look names <SIMPLE_PATH>/mlx_kernels (the environment's SIMPLE_PATH when it
# is an absolute path, else the installation compiled in), keeps a directory MLX's own variable names, and where it
# can have none says why and goes on. A run on an empty cache and one on the cache it left pass with the same counts,
# and the second writes nothing. The directories are scratch ones of the report, and the build's own.
kernel_cache() {
    local scratch="$report/kernel-cache-scratch" node=("$test_exec" test=gpu_route suite=gpu_node mlx=yes) step
    mkdir -m 700 "$scratch" "$scratch/moved" "$scratch/installation" "$scratch/blocked"
    : > "$scratch/blocked/mlx_kernels"
    for step in empty filled; do
        run "kernel-cache-$step" env MLX_PTX_CACHE_DIR="$scratch/moved" "$test_exec" test=gpu_route mlx=yes
        require_text "kernel-cache-$step" "kernel cache: $scratch/moved"
        (cd "$scratch/moved" && find . -type f -exec cksum {} + | sort -k3) > "$report/kernel-cache-$step/entries"
        grep -E '^(PASS|FAIL): |^Test groups: |^Assertions: ' "$report/kernel-cache-$step/output.log" |
            sed -E 's/, +[0-9.]+ s\)$/)/' > "$report/kernel-cache-$step/counts"
    done
    [[ -s $report/kernel-cache-empty/entries ]] || fail 'The run on an empty kernel cache left no entry'
    cmp -s "$report/kernel-cache-empty/entries" "$report/kernel-cache-filled/entries" ||
        fail 'The run on the filled kernel cache wrote to it'
    cmp -s "$report/kernel-cache-empty/counts" "$report/kernel-cache-filled/counts" ||
        fail 'The runs on the empty and the filled kernel cache differ in their counts'
    run kernel-cache-installation env SIMPLE_PATH="$scratch/installation" "${node[@]}"
    require_text kernel-cache-installation "kernel cache: $scratch/installation/mlx_kernels"
    [[ $(stat -c %a "$scratch/installation/mlx_kernels") == 700 ]] || fail 'The kernel cache made is not private'
    run kernel-cache-compiled-in env -u SIMPLE_PATH "${node[@]}"
    require_text kernel-cache-compiled-in "kernel cache: $SIMPLE_PATH/mlx_kernels"
    run kernel-cache-relative env SIMPLE_PATH=installation "${node[@]}"
    require_text kernel-cache-relative "kernel cache: $SIMPLE_PATH/mlx_kernels"
    run kernel-cache-blocked env SIMPLE_PATH="$scratch/blocked" "${node[@]}"
    require_line kernel-cache-blocked '^kernel cache: none: .*is not a directory'
}
run revision git -C "$root" rev-parse HEAD
run tree git -C "$root" status --short
git -C "$root" diff --binary HEAD -- src cmake CMakeLists.txt > "$report/source.patch"
run host uname -sm
run config grep -E '^(BUILD_TESTS|USE_MLX|CMAKE_BUILD_TYPE|CMAKE_INSTALL_PREFIX):' "$build/CMakeCache.txt"
require_line config '^BUILD_TESTS:BOOL=ON$'
export SIMPLE_PATH
SIMPLE_PATH=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' "$build/CMakeCache.txt")
export PATH="$build/production:$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS=local OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=4 OMP_WAIT_POLICY=PASSIVE
unset MLX_ENABLE_TF32
test_exec="$build/production/simple_test_exec"
# The kernels' CUDA texts where there is a clang, with or without a CUDA toolkit: its CUDA front end on every text,
# then the unit cases on the host against the Metal texts; each must also fail on its planted error.
if command -v clang > /dev/null 2>&1 && command -v clang++ > /dev/null 2>&1; then
    run cuda-texts python3 -I "$root/scripts/mlx_cuda_text.py" check --plant --clang "$(command -v clang)"
    require_line cuda-texts 'kernels, all as expected$'
    run cuda-texts-host python3 -I "$root/scripts/mlx_cuda_text.py" run --plant --cxx "$(command -v clang++)"
    require_line cuda-texts-host 'unit cases, all as expected$'
fi
run suites "$test_exec" test=gpu_route suite=list
require_line suites '^[[:space:]]*continuous_view[[:space:]]*$'
if [[ $mode == cuda ]]; then
    run card nvidia-smi
    run loader ldd "$build/production/simple_exec"
fi
run info "$build/production/simple_exec" prg=info_machine
revision=$(git -C "$root" rev-parse --short=8 HEAD)
require_line info "SIMPLE Git Commit: +${revision:0:8}"
if [[ $mode == cpu ]]; then
    require_line config '^USE_MLX:BOOL=OFF$'
    run fast "$root/scripts/run_fast_gate.sh" "$build"
    run reconstruction ctest --test-dir "$build" --output-on-failure --no-tests=error -R '^(lib_reconstruction|rec3D_solve|rec3D_frac_update)$'
    run pcg-auto "$test_exec" test=gpu_route suite=pcg_reconstruction mlx=auto
    require_line pcg-auto 'PCG COMPUTE ROUTE CPU \(mlx=auto'
else
    require_line config '^USE_MLX:BOOL=ON$'
    if [[ $mode == cuda ]]; then
        require_line info 'backend[[:space:]]*:[[:space:]]*[Cc][Uu][Dd][Aa]'
    else
        require_line info 'backend[[:space:]]*:[[:space:]]*[Mm]etal'
    fi
    require_line info 'usable[[:space:]]*:[[:space:]]*yes, custom kernels included'
    run gpu-required "$test_exec" test=gpu_route mlx=yes
    require_line gpu-required 'view pipeline on the device'
    run pcg-auto "$test_exec" test=gpu_route suite=pcg_reconstruction mlx=auto
    require_line pcg-auto 'PCG COMPUTE ROUTE GPU \(mlx=auto\)'
    run polar "$test_exec" test=lib_polar_matching
    if [[ $mode == cuda ]]; then
        kernel_cache
    elif grep -q 'kernel cache' "$report/info/output.log"; then
        fail 'A kernel cache is described on Metal, which keeps none'
    fi
fi
printf 'PASS (%s). Logs: %s\n' "$mode" "$report"
