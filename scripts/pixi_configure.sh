#!/usr/bin/env bash
set -euo pipefail

cxx="$CONDA_PREFIX/bin/g++"
cxx_flags=()
if [[ $(uname -s) == Darwin ]]; then
    cxx=/usr/bin/clang++
    sdk=$(xcrun --sdk macosx --show-sdk-path)
    cxx_flags=("-DCMAKE_CXX_FLAGS=-isystem \"$sdk/usr/include/c++/v1\"" "-DSIMPLE_CXX_RUNTIME=$sdk/usr/lib/libc++.tbd")
fi
# On Linux the GPU route is the cuda environment (pixi run -e cuda build). Without CUDA in the environment a visible
# GPU would turn MLX on against the system's CUDA libraries, which the environment's linker does not search.
mlx_flags=()
if [[ $(uname -s) == Linux && ! -x "$CONDA_PREFIX/bin/nvcc" ]]; then
    mlx_flags=(-DUSE_MLX=OFF)
fi
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DFORTLS=OFF -DNICE=OFF \
    -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DCMAKE_C_COMPILER="$CONDA_PREFIX/bin/gcc" -DCMAKE_CXX_COMPILER="$cxx" \
    -DCMAKE_Fortran_COMPILER="$CONDA_PREFIX/bin/gfortran" -DPython3_EXECUTABLE="$CONDA_PREFIX/bin/python3" \
    ${cxx_flags[@]+"${cxx_flags[@]}"} ${mlx_flags[@]+"${mlx_flags[@]}"} "$@"
