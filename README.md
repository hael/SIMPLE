           _______ _____ _______  _____         _______
          |______   |   |  |  | |_____] |      |______
          ______| __|__ |  |  | |       |_____ |______  v4.0.0

# SIMPLE

![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)
![Build](https://img.shields.io/badge/build-CMake-blue)
![Compiler](https://img.shields.io/badge/compiler-gcc%20%7C%20gfortran-orange)
![FFTW](https://img.shields.io/badge/dependency-FFTW%203.x-green)
![Version](https://img.shields.io/badge/version-4.0.0-brightgreen)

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

Stable release (v3.0.1):

https://github.com/hael/SIMPLE/releases/tag/v3.0.1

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

### System Requirements

-   Linux (Ubuntu 24.04+ recommended; on 24.04 install `gcc-14`, `g++-14` and `gfortran-14`)
-   macOS with a GNU Fortran 14.2+ toolchain (e.g. Homebrew `gcc`)
-   CMake ≥ 3.25 (≥ 3.26 for NICE)
-   GNU gcc, g++ & gfortran ≥ 14.2 (on macOS, AppleClang may provide C/C++)
-   GNU make or make (SIMPLE downloads and builds its pinned OpenBLAS)
-   Perl
-   FFTW ≥ 3.3 (double + single + threaded builds)
-   libcurl ≥ 7 
-   libTIFF ≥ 4, with libjpeg and zlib
-   GTK 3 development files and pkg-config, for the viewer `simple_viewer` (SIMPLE downloads and builds its pinned gtk-fortran); optional: `cmake -DUSE_GTK=OFF` or `./compile_*.sh --exclude-gtk` builds without them, e.g. on an HPC cluster
-   jbigkit ≥ 2 (optional)
-   Python ≥ 3.7 (NICE: Python 3.10–3.13)

------------------------------------------------------------------------

### Standard Build

#### 1️⃣ Obtain source

Stable release: download the source from the
[release page](https://github.com/hael/SIMPLE/releases/tag/v3.0.1) and build it
with the instructions it ships; the requirements and steps below are for the
current source tree.

Or clone:

``` bash
git clone https://github.com/hael/SIMPLE.git
cd SIMPLE
```

------------------------------------------------------------------------

#### 2️⃣ Build

``` bash
mkdir build
cd build
cmake ..
make -j install
```

------------------------------------------------------------------------

#### 3️⃣ Environment Setup

For bash:

``` bash
cat add2.bashrc >> ~/.bashrc
```

For tcsh/csh:

``` bash
cat add2.tcshrc >> ~/.tcshrc
```

Minimal manual setup:

Add to `PATH`:

    <simple_path>/build/bin
    <simple_path>/build/scripts

Define (`SIMPLE_PATH` is the install prefix, `build/` by default):

    SIMPLE_PATH=<simple_path>/build
    SIMPLE_QSYS=local

------------------------------------------------------------------------

### ⚙ Advanced Configuration

Custom install directory:

``` bash
cmake -DCMAKE_INSTALL_PREFIX=<install_dir> ..
make -j install
```

Custom compiler / FFTW paths:

``` bash
FFTW_DIR=<fftw_path> cmake -DCMAKE_Fortran_COMPILER=<gfortran_path> \
  -DCMAKE_C_COMPILER=<gcc_path> -DCMAKE_CXX_COMPILER=<g++_path> ..
make -j install
```

------------------------------------------------------------------------

### 🖥️ GUI Build (NICE)

If the default `python3` is not 3.10–3.13, add
`-DPython3_EXECUTABLE=<python3.12_path>` to the `cmake` line.

``` bash
mkdir build
cd build
cmake .. -D NICE=on
make -j install
nice_local
```

------------------------------------------------------------------------

## 📚 Documentation

https://hael.github.io/SIMPLE/

The MkDocs site's pages and assets live in [docs/](docs/index.md), with
configuration in `mkdocs.yml`. Internal policies and developer documentation live
in `doc/`.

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
