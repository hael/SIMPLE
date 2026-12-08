#!/bin/bash
# Tests are built by default (simple_test_exec and the *_tester modules) and the fast
# gate runs before installation; --exclude-tests builds the library and executables only.
# This cluster build is without GTK 3 by default (no simple_viewer; cmake -DUSE_GTK=OFF);
# --include-gtk builds simple_viewer, --exclude-gtk is accepted and changes nothing.
# --exclude-mlx builds without mlx-fortran, so without the GPU route (cmake -DUSE_MLX=OFF).
BUILD_TESTS=ON
USE_GTK=OFF
MLX_ARG=""
ROOT="$(cd "$(dirname "$0")" && pwd)"
source "$ROOT/scripts/simple_build_jobs.sh" || exit $?
for arg in "$@"; do
    case "$arg" in
        --exclude-tests) BUILD_TESTS=OFF ;;
        --exclude-gtk) USE_GTK=OFF ;;
        --exclude-mlx) MLX_ARG="-DUSE_MLX=OFF" ;;
        --include-gtk) USE_GTK=ON ;;
        -h|--help)
            echo "usage: $(basename "$0") [--exclude-tests] [--exclude-gtk|--include-gtk] [--exclude-mlx]"
            echo "Default jobs: available CPUs, or CMAKE_BUILD_PARALLEL_LEVEL when set."
            exit 0
            ;;
        *) echo "$(basename "$0"): unknown option: $arg (see --help)" >&2; exit 1 ;;
    esac
done
JOBS=$(simple_build_jobs) || exit $?
gccversion="15.2.0"
module purge
module load cmake/3.25.2
echo "Compiling SIMPLE with gcc$gccversion"
module load gcc/$gccversion
rm -r build_gcc$gccversion
mkdir build_gcc$gccversion
cd build_gcc$gccversion
cmake -DBUILD_TESTS=${BUILD_TESTS} -DUSE_GTK=${USE_GTK} ${MLX_ARG} -D USE_ARCHOPT=OFF ..
make -j"$JOBS" || exit $?
# Unless --exclude-tests is given, the build-time test gate (scripts/run_fast_gate.sh)
# runs between build and install: a failed gate is a failed build and
# nothing is installed; its status is the script's status.
if [ "$BUILD_TESTS" = ON ]; then "$ROOT/scripts/run_fast_gate.sh" "$PWD" || GATE_RC=$?; fi
[ "${GATE_RC:-0}" = 0 ] && { make -j"$JOBS" install || exit $?; }
cd ..
chmod -R 777 build_gcc$gccversion
module unload gcc/$gccversion
exit ${GATE_RC:-0}
