#!/bin/bash
# Tests are built by default (simple_test_exec and the *_tester modules) and the fast
# gate runs before installation; --exclude-tests builds the library and executables only.
# --exclude-gtk builds without GTK 3, so without simple_viewer (cmake -DUSE_GTK=OFF; HPC hosts).
# --exclude-mlx builds without mlx-fortran, so without the GPU route (cmake -DUSE_MLX=OFF).
# High-level tests are registered but run only by an explicit `ctest -L highlevel`.
BUILD_TESTS=ON
USE_GTK=ON
MLX_ARG=""
ROOT="$(cd "$(dirname "$0")" && pwd)"
source "$ROOT/scripts/simple_build_jobs.sh" || exit $?
for arg in "$@"; do
    case "$arg" in
        --exclude-tests) BUILD_TESTS=OFF ;;
        --exclude-gtk) USE_GTK=OFF ;;
        --exclude-mlx) MLX_ARG="-DUSE_MLX=OFF" ;;
        -h|--help)
            echo "usage: $(basename "$0") [--exclude-tests] [--exclude-gtk] [--exclude-mlx]"
            echo "Default jobs: available CPUs, or CMAKE_BUILD_PARALLEL_LEVEL when set."
            exit 0
            ;;
        *) echo "$(basename "$0"): unknown option: $arg (see --help)" >&2; exit 1 ;;
    esac
done
JOBS=$(simple_build_jobs) || exit $?
rm -rf build
mkdir build
cd build
cmake -DBUILD_TESTS=${BUILD_TESTS} -DUSE_GTK=${USE_GTK} ${MLX_ARG} .. -D USE_COARRAYS=ON
make -j"$JOBS" || exit $?
# Unless --exclude-tests is given, run the ordinary fast gate and the
# capability-gated coarray smoke test before installation.
if [ "$BUILD_TESTS" = ON ]; then
    "$ROOT/scripts/run_fast_gate.sh" "$PWD" || GATE_RC=$?
    if [ "${GATE_RC:-0}" = 0 ]; then
        echo "-------------------- COARRAY SMOKE TEST --------------------"
        ctest -R '^coarrays$' --no-tests=error --output-on-failure || GATE_RC=$?
    fi
fi
[ "${GATE_RC:-0}" = 0 ] && { make -j"$JOBS" install || exit $?; }
exit ${GATE_RC:-0}
