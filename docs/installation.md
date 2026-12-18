# Installation

These instructions follow the current `master` branch. Build requirements and
commands can differ for older releases. Run commands from the repository root
unless a section says otherwise.

## System requirements

| Component | Requirement |
| --- | --- |
| Platform | Linux or macOS with a supported GNU Fortran toolchain |
| CMake | 3.25 or newer for the core build; 3.26 or newer for NICE |
| Fortran | GNU Fortran 14.0 or newer; automatic compiler detection selects 14.2 or newer |
| C and C++ | GCC/G++ on Linux; GCC/G++ or AppleClang on macOS |
| Build tools | GNU make, Git, and Perl |
| Python | 3.7 or newer for core build scripts and tests |
| FFTW 3 | Development headers, double-precision `fftw3`, single-precision `fftw3f`, and single-precision threading support (`fftw3f_threads` or `fftw3f_omp`) |
| Image and network libraries | Development headers and libraries for TIFF, JPEG, zlib, and libcurl |
| Desktop viewer | GTK 3 and pkg-config when `USE_GTK=ON` (the default) |
| GPU route (MLX) | When `USE_MLX=ON` (the default on Apple silicon and on Linux with an NVIDIA driver): Homebrew's `mlx` and `mlx-c` on macOS; the CUDA toolkit (12.8, 12.9 or 13.0) and cuDNN 9 on Linux |
| NICE web interface | Python 3.10–3.13 with `sqlite3` and `venv`; Python 3.12 is the build helper's first choice |

Use a matching GNU C/C++/Fortran toolchain where possible. CMake selects an
available GNU toolchain automatically; explicit compiler paths are described
under [Custom compilers and library paths](#custom-compilers-and-library-paths).

SIMPLE builds its pinned OpenBLAS for BLAS/LAPACK and, when the desktop viewer
is enabled, its pinned gtk-fortran with the selected compiler. Install GTK 3
itself through the system package manager. MPI, CUDA, and system BLAS/LAPACK
packages are not required for the standard CPU build.

The authoritative configuration is in
[CMakeLists.txt](https://github.com/hael/SIMPLE/blob/master/CMakeLists.txt),
[CompilerConfig.cmake](https://github.com/hael/SIMPLE/blob/master/cmake/CompilerConfig.cmake),
and [Dependencies.cmake](https://github.com/hael/SIMPLE/blob/master/cmake/Dependencies.cmake).

## Install dependencies

### Linux: Ubuntu 26.04 example

Ubuntu 26.04 provides a
[GNU Fortran 15 toolchain](https://packages.ubuntu.com/resolute/gfortran).
Install the core dependencies and GTK viewer dependencies with:

```bash
sudo apt-get update
sudo apt-get install gcc g++ gfortran cmake make git perl python3 python3-venv \
  libfftw3-dev libtiff-dev libjpeg-dev zlib1g-dev libcurl4-openssl-dev \
  libgtk-3-dev pkg-config
```

On another Linux release, check that the compiler and CMake meet the requirements
above; the distribution's default compiler may be older. On clusters, load the
compiler, CMake, and library modules supplied by your site. GTK can be omitted
for a [headless build](#building-without-gtk-hpc-clusters).

NICE needs a separate compatible Python installation if the distribution's
`python3` is outside the 3.10–3.13 range. Select that interpreter explicitly as
shown in [NICE](#gui-build-with-nice-new-interface-for-cryoem).

### macOS: Homebrew example

Install Apple's Command Line Tools if they are not already available:

```bash
xcode-select --install
```

With Homebrew installed and on `PATH`, install:

```bash
brew install gcc cmake make git fftw libtiff jpeg-turbo zlib curl pkgconf gtk+3 python@3.12
```

The [Homebrew GCC package](https://formulae.brew.sh/formula/gcc) includes
`gfortran`. The [FFTW package](https://formulae.brew.sh/formula/fftw) supplies the
precision and threading variants; a separate FFTW source build is normally
unnecessary. `pkgconf` supplies the `pkg-config` command used to find GTK 3.

Use `brew --prefix` to find your installation prefix instead of assuming
`/usr/local` or `/opt/homebrew`. If a dependency is installed outside CMake's
search paths, see [Custom compilers and library paths](#custom-compilers-and-library-paths).

## Obtain the source

Clone the current development version:

```bash
git clone https://github.com/hael/SIMPLE.git
cd SIMPLE
```

For a specific published release, obtain its source from
[GitHub Releases](https://github.com/hael/SIMPLE/releases) and use the instructions
shipped with that release.

## Standard build

Configure, build, check, and install:

```bash
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
```

Run each step only after the previous one succeeds. Adjust `8` to the CPU and
memory resources available. The install prefix defaults to the build directory,
so the executables are in `build/bin/` and installed helper scripts in
`build/scripts/`.

Tests are built by default. A manual CMake build does not run the fast gate
until you invoke `scripts/run_fast_gate.sh build` (or build the `check` target).
The gate runs static source/registration checks and the fast CTest suites;
failed checks return a nonzero exit status. Longer workflow tests are separate.

`FORTLS=OFF` skips the optional Fortran language server and editor-plugin setup.
Its CMake default is `ON`; leave it enabled for a development installation
that needs those tools.

For a fresh release build, the repository also provides:

```bash
./compile_clean.sh --jobs 8
```

This helper recreates `build/`, builds the tests, runs the fast gate, and installs
only after it passes. Use the incremental commands above to keep an existing
build directory. `CMAKE_BUILD_PARALLEL_LEVEL` controls parallelism for the other
build helpers, for example `CMAKE_BUILD_PARALLEL_LEVEL=8 ./compile_debug.sh`.

## Environment setup

### Bash and zsh

For the default install prefix, load the generated environment from the
repository root:

```bash
source build/add2.bashrc
```

To load it in future terminals, add a line using the file's absolute path to
`~/.bashrc` or `~/.zshrc`:

```bash
source /absolute/path/to/SIMPLE/build/add2.bashrc
```

Set `SIMPLE_EMAIL` to your own address. The generated file sets `SIMPLE_QSYS=local`
and places the installation's `bin/` and `scripts/` on `PATH`.

### C shell and tcsh

Source the corresponding generated file from your shell configuration:

```csh
source /absolute/path/to/SIMPLE/build/add2.tcshrc
```

### Manual configuration

For Bash or zsh, the equivalent setup is:

```bash
export SIMPLE_PATH="/absolute/path/to/SIMPLE/build"
export PATH="$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS="local"
export SIMPLE_EMAIL="you@example.org"
```

`SIMPLE_PATH` is the **installation prefix**, which is `build/` by default.
With a custom install prefix, use that prefix and its installed `add2.bashrc`
or `add2.tcshrc` instead.

## Testing the build

Check that the installed commands can be found and inspect their help:

```bash
command -v simple_exec
command -v simple_test_exec
simple_exec prg=list
simple_exec prg=solve3D usage=yes
```

Rerun the build's fast gate from the repository root when needed:

```bash
scripts/run_fast_gate.sh build
```

Its log and per-suite timing report are written under `build/test_runs/`.
The `simple_test_exec test=units` command also runs the fast unit suites in
one process; the build gate runs the area suites separately and additionally
performs the static checks. See the
[test environment policy](https://github.com/hael/SIMPLE/blob/master/doc/policies/test_environment_policy.md)
for library and high-level workflow tests.

## Building without GTK (HPC clusters)

GTK is required by the desktop `simple_viewer`, including its `select2D` and
`pick_positions` windows. For a host without a desktop viewer:

```bash
cmake -S . -B build -DUSE_GTK=OFF -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
```

This skips GTK 3, pkg-config's GTK lookup, gtk-fortran, and `simple_viewer`.
The command-line processing workflows remain available. NICE is a separate
option and can be enabled in a build without GTK.

The clean-build equivalent is `./compile_clean.sh --exclude-gtk --jobs 8`.
For binaries intended for a different CPU, review `USE_ARCHOPT`: setting it to
`OFF` disables SIMPLE's native architecture flags. The compiler and external
libraries must also be appropriate for the machines that will run the build.

## The GPU route (MLX)

With `USE_MLX=ON` (the default on Apple silicon and on Linux where the loader finds
NVIDIA's driver) the build fetches [mlx-fortran](https://github.com/hael/mlx-fortran),
builds it with SIMPLE's compilers into `.deps/mlx/` and links it. A build with MLX
changes no result and no route by itself: every program runs on the CPU unless asked.
`simple_exec prg=info_machine` reports whether this process can use the node's GPU,
with the custom kernels the GPU route needs.

The route is chosen at run time by `refine3D` and `solve3D`'s key `mlx`, for every
part of a run alike:

| `mlx=` | What a part does |
| --- | --- |
| `no` (default) | the CPU route |
| `yes` | the GPU route for the dense probability table of `refine=prob` (its rows and its joint in-plane screen); a part that cannot use the GPU stops with the reason; refused in a build without MLX |
| `auto` | the GPU route where the part's node has a usable GPU with custom kernels, the CPU route otherwise, and says which in its log |

On an NVIDIA card every process compiles the GPU route's kernels before it uses
them, a second or more a kernel. SIMPLE keeps the compiled kernels in `mlx_kernels`
under the installation (`SIMPLE_PATH`; the build folder of a default build), so a
later process loads them instead. The directory is made at the first run on a GPU,
for the user who runs it; `info_machine` shows it as `kernel cache`, or `none` with
the reason. It is used only by the user who owns it and only while no other user
can write to it: on an installation that several users share, or one you cannot
write to, set `MLX_PTX_CACHE_DIR` to a directory of your own to have a cache. The
same variable moves the cache, for example to a node's local disk. Deleting the
directory is safe: the next run fills it again. Apple silicon keeps no such cache.

The number of parts and the threads of each part are used as you give them
(`nparts`, `nthr`), or estimated. With `nparts=0`, `refine3D` and `solve3D` estimate
the number of parts from the node's memory, on the route `mlx` names: as many parts
as the host's memory holds, and under `mlx=yes` or `mlx=auto` as the GPU's memory
holds too. Leave `nthr` out and the cores are divided evenly over the parts; cores
the division leaves over stay unused, so that every part runs at the same speed.
`ncpus` caps the CPU threads of the whole run and `ngpus` the GPUs;
`simple_exec prg=info_machine ncpus=8 ngpus=0` prints what a run would be allowed.

The GPU route has been measured on Apple silicon only; it is not validated on
NVIDIA cards, where `mlx=auto` is not recommended yet. To build without it, pass
`--exclude-mlx` to the build helpers or `-DUSE_MLX=OFF` to CMake: nothing of the
library is then fetched, compiled or linked. To build a local checkout of
mlx-fortran as it is, set `-DSIMPLE_MLXF_SOURCE_DIR=<checkout>` once on the build
tree. The contract, the tests and the measurements are in the
[MLX backend policy](https://github.com/hael/SIMPLE/blob/master/doc/policies/mlx_backend_policy.md).

## GUI build with NICE (New Interface for CryoEM)

NICE is the optional web interface; it is separate from the GTK desktop viewer.
Use CMake 3.26 or newer: NICE's asset preparation uses a copy command introduced
in [CMake 3.26](https://cmake.org/cmake/help/v3.26/release/3.26.html).
Install Python 3.10–3.13 with `sqlite3` and `venv` support. The build pins
NumPy 2.2.6 and currently rejects Python 3.14 or newer for NICE.

Enable NICE in the build tree with an explicitly selected interpreter:

```bash
cmake -S . -B build -DNICE=ON -DFORTLS=OFF \
  -DPython3_EXECUTABLE="$(command -v python3.12)"
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
nice_local
```

On Homebrew, use `-DPython3_EXECUTABLE="$(brew --prefix python@3.12)/bin/python3.12"`
if `python3.12` is not on `PATH`.

The build creates a Python virtual environment and prepares NICE under
`build/nice/`; its launcher is `build/bin/nice_local`. Keep that build tree
available. The launcher opens `http://localhost:8000` and prints the local login
details in the terminal. Stop it with Ctrl+C.

For a fresh GUI build, `compile_gui.sh` selects a compatible Python, preferring
3.12. It recreates `build/`, runs the fast gate, and installs. Override its
interpreter and parallelism with:

```bash
NICE_PYTHON3=/absolute/path/to/python3.12 CMAKE_BUILD_PARALLEL_LEVEL=8 ./compile_gui.sh
```

NICE's runtime and launcher are prepared in the build tree even when a custom
native install prefix is selected; the default build-tree installation is the
straightforward layout for NICE.

## Custom installation

### Custom install prefix

For command-line tools installed outside the build directory:

```bash
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local/simple" -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source "$HOME/.local/simple/add2.bashrc"
```

Choose a prefix you can write to, or use your site's installation procedure.

### Custom compilers and library paths

Select compilers explicitly when configuring a new build directory:

```bash
cmake -S . -B build-custom -G "Unix Makefiles" \
  -DCMAKE_Fortran_COMPILER=/path/to/gfortran \
  -DCMAKE_C_COMPILER=/path/to/gcc \
  -DCMAKE_CXX_COMPILER=/path/to/g++ \
  -DCMAKE_PREFIX_PATH=/path/to/dependencies \
  -DFFTW_ROOT=/path/to/fftw \
  -DFORTLS=OFF
```

Then build, check, and install `build-custom` in place of `build`. CMake caches
the compiler selection, so use a new build directory when changing toolchains.
`CMAKE_PREFIX_PATH` helps find headers and all FFTW library variants;
`FFTW_ROOT` identifies the base FFTW installation. The `FFTW_DIR` environment
variable is also recognized by SIMPLE's finder.

For Homebrew libraries outside the default search paths, an example is:

```bash
cmake -S . -B build \
  -DCMAKE_PREFIX_PATH="$(brew --prefix);$(brew --prefix curl);$(brew --prefix zlib)"
```

### Build options

| Option | Default | Purpose |
| --- | --- | --- |
| `CMAKE_BUILD_TYPE` | `Release` | Use `Debug` for runtime checks and debugging symbols |
| `BUILD_TESTS` | `ON` | Build `simple_test_exec` and test suites |
| `USE_GTK` | `ON` | Build the desktop viewer and bundled gtk-fortran |
| `USE_MLX` | `ON` on Apple silicon and on Linux with an NVIDIA driver, otherwise `OFF` | Fetch and build mlx-fortran for the GPU route; `simple_exec prg=info_machine` reports the GPU |
| `NICE` | `OFF` | Prepare the NICE web interface and its Python environment |
| `FORTLS` | `ON` | Set up the optional Fortran language server/editor plugin |
| `USE_ARCHOPT` | `ON` | Enable architecture-specific compiler tuning |

Build helpers accept `--exclude-tests` to omit tests and the fast gate, and
`--exclude-gtk` to omit the desktop viewer and `--exclude-mlx` to build without
mlx-fortran. With manual CMake, set
`-DBUILD_TESTS=OFF` to omit tests and skip the fast-gate step. For an incremental
debug build, configure `-DCMAKE_BUILD_TYPE=Debug` in the existing tree;
`./compile_debug.sh` instead recreates `build/`.

## Dependency caches and offline builds

The first configuration downloads SHA-256-pinned OpenBLAS and, with GTK enabled,
gtk-fortran source archives into `.deps/downloads/`. Their installed libraries
persist outside `build/` in `.deps/numerics/` and `.deps/gtk/`, keyed to the
platform and toolchain; with `USE_MLX=ON` mlx-fortran's clone, build and install are
in `.deps/mlx/`. Clean build helpers reuse compatible cached libraries.

For an offline core build, prepare the required system dependencies and matching
source archives on a connected machine, then copy the archives into the same
`.deps/downloads/` paths. Keep `FORTLS=OFF` to skip its package download. NICE
additionally needs its Python packages and web-asset tooling available; the
source-archive cache alone does not provide an offline NICE installation.

The numerical-provider details and threading limits are documented in the
[BLAS policy](https://github.com/hael/SIMPLE/blob/master/doc/policies/blas_policy.md).

## Updating an existing checkout

Save or commit local edits before updating. From the repository root:

```bash
git status --short
git pull --ff-only
cmake -S . -B build
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
```

Reconfiguration preserves cached options such as `NICE`, `USE_GTK`, the Python
interpreter, and a custom install prefix. With a custom prefix, source its
installed environment file instead. Keep the compiler toolchain stable for
incremental updates; use a new build directory when switching compilers.

## FFTW installation

Prefer your package manager's FFTW development package. If a source build is
needed, download an FFTW 3 release from the
[official download page](https://www.fftw.org/download.html). The following
example uses FFTW 3.3.11 and installs into a user-owned prefix:

```bash
curl -fLO https://www.fftw.org/fftw-3.3.11.tar.gz
tar -xzf fftw-3.3.11.tar.gz
cd fftw-3.3.11

./configure --prefix="$HOME/.local/fftw" --enable-shared --enable-threads
make -j8
make check
make install
make distclean

./configure --prefix="$HOME/.local/fftw" --enable-shared --enable-float --enable-threads
make -j8
make check
make install
```

The first pass builds double precision; the second builds single precision and
its threading library. Use `-DCMAKE_PREFIX_PATH="$HOME/.local/fftw"` and
`-DFFTW_ROOT="$HOME/.local/fftw"` when configuring SIMPLE. For OpenMP-threaded
FFTW, the upstream option is `--enable-openmp`; see the
[FFTW installation manual](https://www.fftw.org/fftw3_doc/Installation-on-Unix.html).
