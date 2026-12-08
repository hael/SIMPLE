#!/usr/bin/env bash
# Tests are built by default (simple_test_exec and the *_tester modules) and the fast
# gate runs before installation; --exclude-tests builds the library and executables only.
# --exclude-gtk builds without GTK 3, so without simple_viewer (cmake -DUSE_GTK=OFF; HPC hosts).
# --exclude-mlx builds without mlx-fortran, so without the GPU route (cmake -DUSE_MLX=OFF).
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

#check conda exists
if ! command -v conda >/dev/null 2>&1; then
  echo "conda does not exist."
  exit 1
fi

mkdir -p build

conda create --prefix `pwd`/build/simple-conda conda-forge::gcc=15.2.0 conda-forge::gxx=15.2.0 conda-forge::gfortran=15.2.0 conda-forge::fftw conda-forge::libtiff conda-forge::jbig conda-forge::jpeg conda-forge::gtk3 conda-forge::pkg-config python=3.10 cmake
export PATH=`pwd`/build/simple-conda/bin:$PATH
export LD_LIBRARY_PATH=`pwd`/build/simple-conda/lib:$LD_LIBRARY_PATH
cd build
cmake -DBUILD_TESTS=${BUILD_TESTS} -DUSE_GTK=${USE_GTK} ${MLX_ARG} -D NICE=ON -D TIFF_INCLUDE_DIR=`pwd`/simple-conda/include -D TIFF_LIBRARY_RELEASE=`pwd`/simple-conda/lib/libtiff.so -D CMAKE_PREFIX_PATH=`pwd`/simple-conda ..
make -j"$JOBS" || exit $?
# Unless --exclude-tests is given, the build-time test gate (scripts/run_fast_gate.sh)
# runs between build and install: a failed gate is a failed build and
# nothing is installed; its status is the script's status.
if [ "$BUILD_TESTS" = ON ]; then "$ROOT/scripts/run_fast_gate.sh" "$PWD" || GATE_RC=$?; fi
[ "${GATE_RC:-0}" = 0 ] && { make -j"$JOBS" install || exit $?; }
exit ${GATE_RC:-0}
