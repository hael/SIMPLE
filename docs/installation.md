# Installation

This guide covers building SIMPLE on Linux and macOS, including Linux HPC clusters. SIMPLE uses POSIX system calls
for files, worker processes and sockets. Build from the [`master` branch](guides/development_model.md).
By default, the build runs its own tests before installation.

There are two routes. The recommended one uses [Pixi](https://pixi.prefix.dev/latest/), a package manager that puts
the compilers and libraries SIMPLE needs into a folder of the checkout, from the conda-forge channel. It needs no
administrator rights and leaves the rest of the system alone. The other route builds with compilers and libraries
you install yourself, from your system's package manager or your cluster's modules; it is described under
[Build without Pixi](#build-without-pixi). Run the commands on this page from the root of the checkout unless a
section says otherwise.

## Install with Pixi

### Requirements

=== "Linux"

    - Linux on x86-64 or ARM64 with glibc 2.28 or newer: Ubuntu 20.04, Debian 10, RHEL 8 or Rocky Linux 8, and
      their successors.
    - Git and curl.
    - About 5 GB of disk for the environment, the build, SIMPLE's caches and Pixi's package cache.
    - A network connection for the first build: it downloads the environment from conda-forge, and SIMPLE's pinned
      OpenBLAS and gtk-fortran from GitHub.

=== "macOS"

    - macOS on Apple silicon or Intel, with Apple's Command Line Tools: `xcode-select --install` if they are not
      installed yet.
    - Git and curl, which the Command Line Tools provide.
    - About 5 GB of disk for the environment, the build, SIMPLE's caches and Pixi's package cache.
    - A network connection for the first build: it downloads the environment from conda-forge, and SIMPLE's pinned
      OpenBLAS and gtk-fortran from GitHub.
    - On Apple silicon, [Homebrew](https://brew.sh)'s `mlx` and `mlx-c`: the build includes the GPU route there by
      default and stops without them, unless you turn the route off (see [The GPU route](#the-gpu-route-mlx)).

### Install Pixi

```shell
curl -fsSL https://pixi.sh/install.sh | bash
```

The installer puts `pixi` into `~/.pixi/bin` and adds that folder to `PATH` in your shell's start-up file. Open a new
terminal afterwards. [Pixi's documentation](https://pixi.prefix.dev/latest/) describes the other ways to install it.
If a later step says that the workspace needs a newer Pixi, run `pixi self-update`.

### Get the source

```shell
git clone https://github.com/hael/SIMPLE-Cryo.git
cd SIMPLE-Cryo
```

### Build and install

```shell
pixi run build
```

The first time, this command creates the environment, with exactly the package versions recorded in `pixi.lock`.
Then it runs four steps, each of which is also a task of its own: `configure` sets up a Release build with its tests
in `build/`, `compile` checks the source tree and compiles it, `gate` runs the fast test suites, and
`install` installs into `build/`, only after the gate has passed. `pixi task list` lists the tasks.

The first build takes a few minutes on a multicore workstation; most of it is compiling, SIMPLE's own OpenBLAS
included. Later builds compile only what changed. The compiler runs as many jobs as the machine has cores;
`CMAKE_BUILD_PARALLEL_LEVEL=8 pixi run build` runs eight.

<figure class="figure-placeholder" style="--figure-width: 640px; --figure-ratio: 16 / 7" markdown>
<div class="figure-placeholder__box" markdown>:material-image-outline:</div>
<figcaption>Suggested image: a terminal at the end of a first <code>pixi run build</code>: the fast gate's
summary with every suite passed, then the installation into <code>build/</code>.</figcaption>
</figure>

### Load SIMPLE in your shell

```shell
source build/add2.bashrc
```

The file sets `SIMPLE_PATH` to the installation, `build/`, puts its `bin/` and `scripts/` folders on `PATH` and sets
`SIMPLE_QSYS=local`. To have SIMPLE in every new terminal, add the same line with the file's absolute path to
`~/.bashrc` or `~/.zshrc`, from the checkout:

```shell
echo "source $PWD/build/add2.bashrc" >> ~/.bashrc
```

Set `SIMPLE_EMAIL` to your own address after that line. In tcsh, source `build/add2.tcshrc` instead. You do not need
to enter the Pixi environment to run SIMPLE: its programs find the environment's libraries by themselves, in a
terminal and in a batch job alike.

### Check the installation

```shell
simple_exec prg=info_machine
simple_exec prg=list
```

`info_machine` describes the node as SIMPLE sees it: its cores, its memory and whether a GPU can be used. `list`
prints the programs.

!!! warning "Keep the `.pixi` folder"
    The installed programs load their libraries from the `.pixi/` folder of the checkout. Deleting it, or running
    `pixi clean`, breaks the installation until the next `pixi run build`.

### Update

```shell
git pull --ff-only
pixi run build
```

When an update changes `pixi.lock`, Pixi updates the environment first. The build then compiles what changed, runs the
gate and installs. If an existing macOS build still names Pixi's G++ in `build/CMakeCache.txt`, run
`pixi run configure --fresh` once before `pixi run build` to select Clang.

### Options with Pixi

Pass a CMake option to the `configure` task once. CMake keeps it in `build/`, and every later `pixi run build` uses it:

```shell
pixi run configure -DUSE_GTK=OFF
pixi run build
```

The options are listed under [Build options](#build-options). The Pixi tasks turn off `FORTLS`, the Fortran
language server for editors; `pixi run configure -DFORTLS=ON` turns it on. `pixi run build-nice` builds SIMPLE with
the [NICE web interface](#nice-the-web-interface), and `pixi run -e cuda build` builds it in a second environment
with NVIDIA's CUDA compiler and libraries, for [the GPU route](#the-gpu-route-mlx) on Linux.

!!! note "One route per build folder"
    CMake records the compilers a build folder was set up with, and the two routes use different ones. To change a
    `build/` from one route to the other, delete it first.

### Where Pixi keeps its files

The environment is in `.pixi/`, the build and the installation in `build/`, and the archives SIMPLE downloads and the
libraries it builds once (OpenBLAS, gtk-fortran and mlx-fortran) in `.deps/`. Pixi keeps the packages it downloads in a
cache in your home folder, shared by all checkouts; `pixi info` shows where.

Both `pixi shell` and `pixi run` select the environment's GFortran and set `CC` and `CXX` to Clang on macOS
or GCC and G++ on Linux. For example, run `pixi run ctest --test-dir build -L fast` to use the environment's
CTest. A batch script that needs the environment activates it with

```shell
eval "$(pixi shell-hook --manifest-path /absolute/path/to/SIMPLE-Cryo/pixi.toml)"
```

## Build without Pixi

This route suits a cluster whose modules provide the compilers, or a machine whose packages already meet the
requirements below.

### Requirements

| Component | Requirement |
| --- | --- |
| Platform | Linux or macOS with a supported GNU Fortran toolchain |
| CMake | 3.25 or newer for the core build; 3.26 or newer for NICE |
| Fortran | GNU Fortran 14.0 or newer with OpenMP support |
| C and C++ | GCC/G++ on Linux; Clang (Apple's, or conda-forge's as the Pixi build uses) or GCC/G++ on macOS |
| Build tools | GNU make, Git, and Perl |
| Python | 3.7 or newer for core build scripts and tests |
| FFTW 3 | Development headers, double-precision `fftw3`, single-precision `fftw3f`, and single-precision threading support (`fftw3f_threads` or `fftw3f_omp`) |
| Image and network libraries | Development headers and libraries for TIFF, JPEG, zlib, and libcurl |
| Desktop viewer | GTK 3 and pkg-config when `USE_GTK=ON` (the default) |
| GPU route (MLX) | When `USE_MLX=ON` (the default on Apple silicon and on Linux with an NVIDIA driver): Homebrew's `mlx` and `mlx-c` on macOS; the CUDA toolkit (12.8, 12.9 or 13.0) and cuDNN 9 on Linux |
| NICE web interface | Python 3.10–3.13 with `sqlite3` and `venv`; Python 3.12 is the build helper's first choice |

On first configuration, SIMPLE checks `gfortran-16`, `gfortran-15`, `gfortran-14` and `gfortran` and selects
the newest version at least 14.2. It looks for matching GCC and G++ alongside that compiler. If no candidate
qualifies, CMake tries its default compiler. A toolchain file or an explicit Fortran compiler skips this search.
You can set `FC`, `CC` and `CXX` in the environment or supply paths as described under
[Custom compilers and library paths](#custom-compilers-and-library-paths).

SIMPLE builds its pinned OpenBLAS for BLAS and LAPACK and, when the desktop viewer is enabled, its pinned gtk-fortran
with the selected compiler. GTK 3 itself comes from the system's package manager. CUDA and system BLAS or
LAPACK packages are not required for the standard CPU build. The authoritative configuration is in
[CMakeLists.txt](https://github.com/hael/SIMPLE-Cryo/blob/master/CMakeLists.txt),
[CompilerConfig.cmake](https://github.com/hael/SIMPLE-Cryo/blob/master/cmake/CompilerConfig.cmake),
and [Dependencies.cmake](https://github.com/hael/SIMPLE-Cryo/blob/master/cmake/Dependencies.cmake).

### Install the dependencies

=== "Linux"

    Ubuntu 26.04 provides a [GNU Fortran 15 toolchain](https://packages.ubuntu.com/resolute/gfortran). Install the
    core dependencies and those of the desktop viewer with:

    ```shell
    sudo apt-get update
    sudo apt-get install gcc g++ gfortran cmake make git perl python3 python3-venv \
      libfftw3-dev libtiff-dev libjpeg-dev zlib1g-dev libcurl4-openssl-dev \
      libgtk-3-dev pkg-config
    ```

    On another Linux release, check that the compiler and CMake meet the requirements above: a distribution's default
    compiler may be older. On a cluster, load the compiler, CMake and library modules your site supplies. GTK can be
    left out for a [build without GTK](#building-without-gtk-hpc-clusters).

    NICE needs a separate Python if the distribution's `python3` is outside 3.10–3.13; select it explicitly as
    shown under [NICE](#nice-the-web-interface).

=== "macOS"

    Install Apple's Command Line Tools if they are not installed yet:

    ```shell
    xcode-select --install
    ```

    With [Homebrew](https://brew.sh) installed and on `PATH`, install:

    ```shell
    brew install gcc cmake make git fftw libtiff jpeg-turbo zlib curl pkgconf gtk+3 python@3.12
    ```

    The [Homebrew GCC package](https://formulae.brew.sh/formula/gcc) includes `gfortran`. The
    [FFTW package](https://formulae.brew.sh/formula/fftw) supplies the precision and threading variants, so a separate
    FFTW build is normally unnecessary. `pkgconf` supplies the `pkg-config` command that finds GTK 3.

    Use `brew --prefix` to find Homebrew's prefix instead of assuming `/usr/local` or `/opt/homebrew`. For a
    dependency outside CMake's search paths, see
    [Custom compilers and library paths](#custom-compilers-and-library-paths).

### Get the source

```shell
git clone https://github.com/hael/SIMPLE-Cryo.git
cd SIMPLE-Cryo
```

### Configure, build, test and install

From the checkout:

```shell
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
```

Run each step only after the previous one succeeds, and adjust `8` to the cores and memory you have. The installation
prefix is the build folder unless you choose another, so the programs land in `build/bin/` and the helper scripts in
`build/scripts/`.

The tests are built by default. A manual build runs the fast gate only when you call `scripts/run_fast_gate.sh build`
(or build the `check` target). The gate runs the static checks of the sources and registrations and the fast test
suites, and returns a nonzero status when a check fails; the longer workflow tests are separate. `FORTLS=OFF` skips
the optional Fortran language server and its editor plug-in; its default is `ON`, which suits a development
installation that wants them.

For a clean Release build in one command, the repository also provides:

```shell
./compile_clean.sh --jobs 8
```

On Linux, a visible NVIDIA GPU enables the [MLX build](#the-gpu-route-mlx) by default.
It needs the CUDA compiler (`nvcc`) and cuDNN development files in addition to the driver.

The clean, debug and GUI scripts check the source tree before replacing the checkout's `build/` folder.
They compile SIMPLE and its tests, run the fast suites and install only after those tests pass.
Use `./recompile.sh` to update an existing build with its current settings. All four scripts accept
`--jobs N` or `-j N`. Without this option the scripts use `CMAKE_BUILD_PARALLEL_LEVEL` if set, or all available cores.

The static checks run temporary scripts under `TMPDIR` if set. Choose a writable directory that permits
execution. With `TMPDIR` unset, the checks prefer a writable checkout so that `/tmp` can be mounted `noexec`.

### Load the environment

In Bash or zsh, load the generated environment from the checkout:

```shell
source build/add2.bashrc
```

To load it in future terminals, add a line with the file's absolute path to `~/.bashrc` or `~/.zshrc`:

```shell
source /absolute/path/to/SIMPLE-Cryo/build/add2.bashrc
```

Set `SIMPLE_EMAIL` to your own address. The file sets `SIMPLE_QSYS=local` and puts the installation's `bin/` and
`scripts/` on `PATH`. In the C shell or tcsh, source the corresponding file from your shell's configuration:

```csh
source /absolute/path/to/SIMPLE-Cryo/build/add2.tcshrc
```

The same settings by hand, for Bash or zsh:

```shell
export SIMPLE_PATH="/absolute/path/to/SIMPLE-Cryo/build"
export PATH="$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS="local"
export SIMPLE_EMAIL="you@example.org"
```

`SIMPLE_PATH` is the **installation prefix**, `build/` by default. With another prefix, use that prefix and the
`add2.bashrc` or `add2.tcshrc` installed there.

### Check the build

Check that the installed commands are found, and read their help:

```shell
command -v simple_exec
command -v simple_test_exec
simple_exec prg=list
simple_exec prg=solve3D usage=yes
```

To run the build's fast gate again, from the checkout:

```shell
scripts/run_fast_gate.sh build
```

Its log and the timing of each suite are written under `build/test_runs/`. `simple_test_exec test=units` runs the
fast unit suites in one process; the gate runs the area suites one by one and adds the static checks.
`simple_test_exec test=list` lists the library and high-level workflow tests.

### Update a build without Pixi

Commit or set aside your own edits first. Then, from the checkout:

```shell
git status --short
git pull --ff-only
cmake -S . -B build
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
```

Configuring again keeps the cached options, such as `NICE`, `USE_GTK`, the Python interpreter and a custom
installation prefix; with a custom prefix, source the environment file installed there. Keep the toolchain the same
for an incremental update, and use a new build folder when you change compilers.

### Custom installation prefix

To install the command-line programs outside the build folder:

```shell
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local/simple" -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source "$HOME/.local/simple/add2.bashrc"
```

Choose a prefix you can write to, or use your site's installation procedure.

### Custom compilers and library paths

Select the compilers explicitly when you configure a new build folder:

```shell
cmake -S . -B build-custom -G "Unix Makefiles" \
  -DCMAKE_Fortran_COMPILER=/path/to/gfortran \
  -DCMAKE_C_COMPILER=/path/to/gcc \
  -DCMAKE_CXX_COMPILER=/path/to/g++ \
  -DCMAKE_PREFIX_PATH=/path/to/dependencies \
  -DFFTW_ROOT=/path/to/fftw \
  -DFORTLS=OFF
```

Then build, check and install `build-custom` in place of `build`. CMake caches the compilers, so use a new build
folder when you change toolchains. `CMAKE_PREFIX_PATH` helps CMake find the headers and every FFTW library variant;
`FFTW_ROOT` names the base FFTW installation, and SIMPLE's finder also reads the `FFTW_DIR` environment variable.

For Homebrew libraries outside the default search paths, for example:

```shell
cmake -S . -B build \
  -DCMAKE_PREFIX_PATH="$(brew --prefix);$(brew --prefix curl);$(brew --prefix zlib)"
```

### FFTW from source

Prefer your package manager's FFTW development package. If you need a source build, download an FFTW 3 release from
the [official download page](https://www.fftw.org/download.html). This example builds FFTW 3.3.11 into a prefix of
your own:

```shell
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

The first pass builds double precision, the second single precision with its threading library. Pass
`-DCMAKE_PREFIX_PATH="$HOME/.local/fftw"` and `-DFFTW_ROOT="$HOME/.local/fftw"` when you configure SIMPLE. For
OpenMP-threaded FFTW the upstream option is `--enable-openmp`; see the
[FFTW installation manual](https://www.fftw.org/fftw3_doc/Installation-on-Unix.html).

## Build options

| Option | Default | Purpose |
| --- | --- | --- |
| `CMAKE_BUILD_TYPE` | `Release` | `Debug` adds run-time checks and debugging symbols |
| `BUILD_TESTS` | `ON` | Build `simple_test_exec` and the test suites |
| `USE_GTK` | `ON` | Build the desktop viewer and the bundled gtk-fortran |
| `USE_MLX` | `ON` on Apple silicon and on Linux with an NVIDIA driver, otherwise `OFF` | Fetch and build mlx-fortran for the GPU route; `simple_exec prg=info_machine` reports the GPU |
| `NICE` | `OFF` | Prepare the NICE web interface and its Python environment |
| `FORTLS` | `ON` (`OFF` in the Pixi tasks) | Set up the optional Fortran language server and its editor plug-in |
| `USE_ARCHOPT` | `ON` | Tune the code for the processor that builds it |

With Pixi, pass an option to `pixi run configure`, as under [Options with Pixi](#options-with-pixi); without it, to
`cmake -S . -B build`. The clean, debug and GUI scripts accept `--exclude-tests` to skip compiling and running tests,
`--exclude-gtk` to leave out the desktop viewer and `--exclude-mlx` to build without mlx-fortran.
All four scripts accept `--exclude-archopt` to disable native CPU tuning. With `./recompile.sh` this
reconfigures the existing build and keeps the setting for later builds.
`./recompile.sh --no-gate` skips running the fast suites. Both ways of skipping tests still check the source tree.
With CMake,
`-DBUILD_TESTS=OFF` leaves out the tests; then skip the `scripts/run_fast_gate.sh` step, which needs them. For an
incremental debug build, set `-DCMAKE_BUILD_TYPE=Debug` in the existing build folder; `./compile_debug.sh` instead
recreates `build/`.

## Building without GTK (HPC clusters)

If you use persistent workers, stop the running workers before upgrading SIMPLE.
Install the same build on the server and worker nodes before restarting them.
The heartbeat carries a 64-bit timestamp and older workers use a different message layout.

GTK is needed by the desktop `simple_viewer`, including its `select2D` and `pick_positions` windows.
For a cluster without a desktop, the examples below omit GTK. They also disable native CPU tuning
so that a Linux login node cannot select instructions unavailable on older compute nodes.
The compiler and external libraries must also suit the machines that will run the build.

With Pixi:

```shell
pixi run configure -DUSE_GTK=OFF -DUSE_ARCHOPT=OFF
pixi run build
```

Without Pixi:

```shell
cmake -S . -B build -DUSE_GTK=OFF -DUSE_ARCHOPT=OFF -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
```

This skips GTK 3, pkg-config's GTK lookup, gtk-fortran and `simple_viewer`; the command-line workflows remain. NICE
is a separate option and can be enabled in a build without GTK. The clean-build equivalent is
`./compile_clean.sh --exclude-gtk --exclude-archopt --jobs 8`.

## The GPU route (MLX)

With `USE_MLX=ON` (the default on Apple silicon and on Linux with a visible NVIDIA GPU) the build fetches
[mlx-fortran](https://github.com/hael/mlx-fortran), builds it with SIMPLE's compilers into `.deps/mlx/` and links it.
A build with MLX changes no result and no route by itself: every program runs on the CPU unless asked.
`simple_exec prg=info_machine` reports whether this process can use the node's GPU, with the custom kernels the GPU
route needs.

=== "Linux"

    The GPU route needs NVIDIA's driver, the CUDA toolkit (12.8, 12.9 or 13.0) and cuDNN 9. With Pixi, the `cuda`
    environment supplies CUDA 13.0 and cuDNN 9 from conda-forge; on a node with the driver, build there:

    ```shell
    pixi run -e cuda build
    ```

    The `cuda` environment downloads about 2 GB and sets `CUDA_HOME` to its own toolkit, even if your shell
    points to another installation. You can leave your shell settings unchanged.

    Without Pixi, load the toolkit and cuDNN from your site's modules or install them from NVIDIA. For GCC 15
    as the CUDA host compiler, use CUDA 13.0 with the cuDNN 9 development package for CUDA 13. SIMPLE can also
    select a separate host GCC up to version 14 for CUDA 12.8 or 12.9.

    To check the GPU setup before starting a native build, run the following from the checkout.
    If the toolkit is outside the usual search paths, set `CUDA_HOME` to the directory containing `bin/nvcc`.

    ```shell
    python3 -I scripts/mlx_cuda_preflight.py
    ```

=== "macOS"

    On Apple silicon, MLX and its C interface come from Homebrew, on both routes:

    ```shell
    brew install mlx mlx-c
    ```

    Install them before the first build: on Apple silicon the build stops if it does not find them. To build without
    the GPU route instead, run `pixi run configure -DUSE_MLX=OFF` before `pixi run build`, or pass `-DUSE_MLX=OFF` to
    CMake.

The route is chosen at run time by the key `mlx` of `refine3D` and `solve3D`, for every part of a run alike:

| `mlx=` | What a part does |
| --- | --- |
| `no` (default) | the CPU route |
| `yes` | the GPU route for the dense probability table of `refine=prob` (its rows and its joint in-plane screen); a part that cannot use the GPU stops with the reason; refused in a build without MLX |
| `auto` | the GPU route where the part's node has a usable GPU with custom kernels, the CPU route otherwise, and says which in its log |

On an NVIDIA card every process compiles the GPU route's kernels before it uses them, a second or more for each.
SIMPLE keeps the compiled kernels in `mlx_kernels` under the installation (`SIMPLE_PATH`; the build folder of a
default build), so that a later process loads them instead. The folder is made at the first run on a GPU, for the
user who runs it; `info_machine` shows it as `kernel cache`, or `none` with the reason. It is used only by the user who
owns it and only while no other user can write to it: on an installation that several users share, or one you cannot
write to, set `MLX_PTX_CACHE_DIR` to a folder of your own to have a cache. The same variable moves the cache, for
example to a node's local disk. Deleting the folder is safe: the next run fills it again. Apple silicon keeps no such
cache.

The number of parts and the threads of each part are used as you give them (`nparts`, `nthr`), or estimated. With
`nparts=0`, `refine3D` and `solve3D` estimate the number of parts from the node's memory, on the route `mlx` names: as
many parts as the host's memory holds, and under `mlx=yes` or `mlx=auto` as the GPU's memory holds too. All parts of
a run take one route: under `mlx=auto` it is decided once for the run, and a part that then cannot use the GPU stops
the run with the reason. Leave `nthr`
out and the cores are divided evenly over the parts; cores the division leaves over stay unused, so that every part
runs at the same speed. `ncpus` caps the CPU threads of the whole run and `ngpus` the GPUs;
`simple_exec prg=info_machine ncpus=8 ngpus=0` prints what a run would be allowed.

The GPU route has been measured on Apple silicon only; it is not validated on NVIDIA cards, where `mlx=auto` is not
recommended yet. To build without it, pass `--exclude-mlx` to the build scripts or `-DUSE_MLX=OFF` to CMake (with
Pixi, to `pixi run configure`): nothing of the library is then fetched, compiled or linked. To build a local checkout
of mlx-fortran as it is, set `-DSIMPLE_MLXF_SOURCE_DIR=<checkout>` once on the build folder. The contract, the tests
and the measurements are kept in the maintainers' record in the `AI_notes` folder of the repository.

## NICE, the web interface

NICE (New Interface for CryoEM) is SIMPLE's optional web interface; it is separate from the GTK desktop viewer. The
build creates a Python virtual environment for it, with packages it downloads from PyPI, and prepares NICE under
`build/nice/`. Its launcher is `build/bin/nice_local`: it opens `http://localhost:8000` and prints the local login
details in the terminal. Stop it with Ctrl+C, and keep the build folder: NICE runs from it.

=== "With Pixi"

    ```shell
    pixi run build-nice
    source build/add2.bashrc
    nice_local
    ```

    `build-nice` builds, tests and installs SIMPLE with NICE, with the environment's Python 3.12. A later
    `pixi run build` builds without NICE again.

=== "Without Pixi"

    NICE needs CMake 3.26 or newer, because its asset preparation uses a copy command introduced in
    [CMake 3.26](https://cmake.org/cmake/help/v3.26/release/3.26.html), and Python 3.10–3.13 with `sqlite3` and
    `venv`. The build pins NumPy 2.2.6 and rejects Python 3.14 or newer for NICE. Enable NICE with an explicitly
    selected interpreter:

    ```shell
    cmake -S . -B build -DNICE=ON -DFORTLS=OFF \
      -DPython3_EXECUTABLE="$(command -v python3.12)"
    cmake --build build --parallel 8
    scripts/run_fast_gate.sh build
    cmake --install build
    source build/add2.bashrc
    nice_local
    ```

    With Homebrew, use `-DPython3_EXECUTABLE="$(brew --prefix python@3.12)/bin/python3.12"` if `python3.12` is not
    on `PATH`.

    For a fresh build with NICE, `compile_gui.sh` selects a compatible Python, preferring 3.12; it recreates `build/`,
    runs the fast gate and installs. Choose its interpreter and parallelism with:

    ```shell
    NICE_PYTHON3=/absolute/path/to/python3.12 CMAKE_BUILD_PARALLEL_LEVEL=8 ./compile_gui.sh
    ```

    NICE's run-time files and launcher are prepared in the build folder even with a custom installation prefix; the
    default installation into the build folder is the simple layout for NICE.

## Dependency caches and offline builds

The first configuration downloads SHA-256-pinned OpenBLAS and, with GTK enabled, gtk-fortran source archives into
`.deps/downloads/`. Their built libraries persist outside `build/` in `.deps/numerics/` and `.deps/gtk/`, keyed to the
platform and the toolchain; with `USE_MLX=ON`, mlx-fortran's clone, build and installation are in `.deps/mlx/`. Clean
builds reuse compatible cached libraries.

For an offline core build without Pixi, install the system dependencies and copy the matching source archives from a
connected machine into the same `.deps/downloads/` paths. Keep `FORTLS=OFF` to skip its package download. NICE also
needs its Python packages and its web-asset tooling, so the archive cache alone does not give an offline NICE
installation. With Pixi, the environment comes from conda-forge, and Pixi needs the network whenever it installs or
updates an environment that its cache does not hold.

The details of the numerical provider and its threading limits are kept in the maintainers' record in the `AI_notes`
folder of the repository.
