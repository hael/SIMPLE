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
fi
printf 'PASS (%s). Logs: %s\n' "$mode" "$report"
