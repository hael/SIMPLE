           _______ _____ _______  _____         _______
          |______   |   |  |  | |_____] |      |______
          ______| __|__ |  |  | |       |_____ |______  v3b1

# SIMPLE

![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)
![Build](https://img.shields.io/badge/build-CMake-blue)
![Compiler](https://img.shields.io/badge/compiler-gcc%20%7C%20gfortran-orange)
![FFTW](https://img.shields.io/badge/dependency-FFTW%203.x-green)
![Version](https://img.shields.io/badge/version-3.0.0-brightgreen)

**SIMPLE** is a high‑performance, end‑to‑end cryo‑EM image processing
and reconstruction platform.

It transforms raw electron microscopy data --- movies, micrographs, and
particle images --- into scientifically meaningful outputs including:

-   2D class averages
-   High-resolution 3D reconstructions
-   Symmetry analysis
-   Atomic-level structural models

SIMPLE supports interactive batch workflows and fully automated
streaming pipelines, scaling seamlessly from single workstations to
distributed HPC environments.

------------------------------------------------------------------------

## 🤝 Development and Support

Development of SIMPLE is a collaboration between the Elmlund lab at the
National Institutes of Health (NIH) and Susan Lea's lab at St. Jude
Children's Research Hospital. It is supported by the Anthropic AI for
Science program.

------------------------------------------------------------------------

## 🏗️  Build Status
[![Build SIMPLE)](https://github.com/hael/SIMPLE/actions/workflows/ci_build.yml/badge.svg?branch=master)](https://github.com/hael/SIMPLE/actions/workflows/ci_build.yml)

------------------------------------------------------------------------

## 🧪  Test Status
[![Test SIMPLE](https://github.com/hael/SIMPLE/actions/workflows/ci_test.yml/badge.svg?branch=master)](https://github.com/hael/SIMPLE/actions/workflows/ci_test.yml)

------------------------------------------------------------------------

## 🔄 Restart Comparisons 
[![Streptavidin 100-restart CI](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/streptavidin_test.yml/badge.svg)](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/streptavidin_test.yml)

https://rmeanapa.github.io/SIMPLE_data_testing/streptavidin/

------------------------------------------------------------------------

## 🦠  Benchmark Datasets
[![Run & Display SIMPLE Data Sets](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/data_testing_frce.yml/badge.svg)](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/data_testing_frce.yml)

https://rmeanapa.github.io/SIMPLE_data_testing/


------------------------------------------------------------------------

## 🚀 Release

Stable release (v3.0.0):

https://github.com/hael/SIMPLE/releases/tag/v3.0.0

Public unit tests:

https://zenodo.org/records/18789533

------------------------------------------------------------------------

## 🧬 Features

-   End-to-end cryo‑EM workflow
-   Streaming data processing
-   HPC scalability
-   Modular architecture
-   Test-driven development
-   Production-ready scientific computing environment

------------------------------------------------------------------------

## 📦 Installation

The current source tree requires **CMake 3.25+** (**3.26+ for NICE**), GNU Fortran **14.0+**
(automatic selection uses **14.2+**), C/C++ compilers, GNU make, Git, Perl,
and Python **3.7+**. Install FFTW 3 with double, single, and single-precision
threading support, plus TIFF, JPEG, zlib, and libcurl development libraries.
SIMPLE builds its pinned OpenBLAS itself.

GTK 3 and pkg-config are required for the desktop `simple_viewer` by default.
Set `USE_GTK=OFF` for a headless build. The optional NICE web interface requires
Python **3.10–3.13** with `sqlite3` and `venv`; `compile_gui.sh` prefers 3.12.

See the [installation guide](docs/installation.md) for Linux and macOS packages,
custom paths, NICE, FFTW, and offline-build preparation.

### Build and configure the environment

```bash
git clone https://github.com/hael/SIMPLE.git
cd SIMPLE
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DFORTLS=OFF
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
simple_exec prg=list
```

Run each step after the previous one succeeds. Adjust `8` for your machine.
The default install prefix is `build/`; `SIMPLE_PATH` must point to the install
prefix. Add an absolute `source /path/to/SIMPLE/build/add2.bashrc` line to
`~/.bashrc` or `~/.zshrc` for future terminals. C shell users source
`build/add2.tcshrc` instead.

The manual build runs the fast gate explicitly before installation.
`./compile_clean.sh --jobs 8` performs a fresh build, gate, and install, recreating
`build/`. Other build helpers use `CMAKE_BUILD_PARALLEL_LEVEL` to limit jobs.
`FORTLS=OFF` skips the optional Fortran language server/editor setup.

### Updating

Save or commit local edits first, then run from the repository root:

```bash
git status --short
git pull --ff-only
cmake -S . -B build
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
```

Cached settings, including custom install paths, are preserved. Source the
installed environment file from your chosen prefix when it differs from `build/`.

### NICE web interface

Enable NICE with a compatible interpreter, then build, check, and install as
above:

```bash
cmake -S . -B build -DNICE=ON -DFORTLS=OFF \
  -DPython3_EXECUTABLE="$(command -v python3.12)"
cmake --build build --parallel 8
scripts/run_fast_gate.sh build
cmake --install build
source build/add2.bashrc
nice_local
```

NICE runs from the configured build tree; retain `build/nice/` and its launcher.
For a fresh GUI build, use `CMAKE_BUILD_PARALLEL_LEVEL=8 ./compile_gui.sh`.

------------------------------------------------------------------------

## 📚 Documentation

https://hael.github.io/SIMPLE/

The MkDocs site's pages and assets live in [docs/](docs/index.md), with
configuration in `mkdocs.yml`. Internal policies and developer documentation live
in `doc/`.

Published content is organized into `tutorials/` for guided learning, `guides/`
for practical tasks, `reference/` for command details,
[`algorithms/`](docs/algorithms/README.md) for algorithm notes, and
`release_notes/` for release announcements. Shared branding lives in `assets/images/`;
tutorial-specific images stay beside their tutorial. The historical tutorial
source, figures, and artwork live in [doc/simple_tutorials/](doc/simple_tutorials/).
MkDocs generates the navigation from the directory structure in `docs/`.

To preview the site locally, install Material for MkDocs and PyMdown Extensions,
then run MkDocs from the repository root:

```bash
python3 -m pip install mkdocs-material pymdown-extensions
python3 -m mkdocs serve
```

Use `$...$` for inline equations and `$$...$$` on separate lines for displayed
equations. MathJax renders the LaTeX notation in the browser; keep equations
outside code fences.

------------------------------------------------------------------------

## 📜 License

SIMPLE is distributed under the **GNU General Public License v3
(GPLv3)** or later.

This software is provided **without warranty**, including without
implied warranty of merchantability or fitness for a particular purpose.

See the GNU General Public License for details.

------------------------------------------------------------------------

## 🧠 Philosophy

SIMPLE combines:

-   High-performance numerical kernels
-   Cryo‑EM domain abstractions
-   Workflow orchestration
-   Engineering discipline

into a scalable scientific application suite built for real experimental
workflows.
