# SIMPLE-Cryo

<p align="center">
  <a href="https://hael.github.io/SIMPLE-Cryo/"><img src="docs/assets/images/SIMPLE_logo.png" alt="SIMPLE" width="520"></a>
</p>

SIMPLE processes single-particle cryo-EM and nanoparticle electron microscopy data, from the microscope's movies to
3D maps and atomic models.

<p align="center"><b><a href="https://hael.github.io/SIMPLE-Cryo/">Read the documentation: hael.github.io/SIMPLE-Cryo</a></b></p>

[![Documentation](https://img.shields.io/badge/docs-hael.github.io%2FSIMPLE--Cryo-1b779d)](https://hael.github.io/SIMPLE-Cryo/)
[![Build on push](https://github.com/hael/SIMPLE-Cryo/actions/workflows/ci_push.yml/badge.svg?branch=master&event=push)](https://github.com/hael/SIMPLE-Cryo/actions/workflows/ci_push.yml)
[![Static gate](https://github.com/hael/SIMPLE-Cryo/actions/workflows/static_gate.yml/badge.svg?branch=master&event=push)](https://github.com/hael/SIMPLE-Cryo/actions/workflows/static_gate.yml)

This page tells a first-time visitor what SIMPLE does and how to install it. The
[documentation](https://hael.github.io/SIMPLE-Cryo/) has the tutorials, the guides, the algorithms and the command
reference.

## What it does

For cryo-EM, SIMPLE corrects the motion of the movies, estimates the contrast transfer function, picks particles,
sorts them into 2D classes without a reference, determines a 3D map *ab initio*, separates structural states and
refines the maps to high resolution. Its companion SINGLE workflows process nanoparticle time series into 3D
reconstructions and atomic models. The workflows run in batch on a workstation or an HPC cluster, or stream beside
the microscope while it collects data, and NICE, a web interface, drives them from a browser.

## Install

[Pixi](https://pixi.prefix.dev/latest/) installs the compilers and libraries SIMPLE needs into the checkout, so the
build needs no administrator rights. On Linux or macOS:

```shell
curl -fsSL https://pixi.sh/install.sh | bash   # installs Pixi; open a new terminal afterwards
git clone https://github.com/hael/SIMPLE-Cryo.git
cd SIMPLE-Cryo
pixi run build                                 # configures, compiles, tests and installs into build-pixi/
source build-pixi/add2.bashrc                  # puts SIMPLE's programs on PATH
simple_exec prg=list
```

The [installation guide](https://hael.github.io/SIMPLE-Cryo/installation.html) covers the build options, the GPU
route, the NICE web interface and the build without Pixi.

## How it is developed

SIMPLE is developed in `master` by continuous integration and continuous delivery: every change is built and tested
automatically, when it is pushed and again every night. We recommend that you clone `master` and update it with
`git pull --ff-only` and `pixi run build`, which is how you get the latest developments. A release branch will be
offered later. [How SIMPLE is developed](https://hael.github.io/SIMPLE-Cryo/guides/development_model.html) describes
the checks.

## Tests on real data

Restart comparisons on a streptavidin dataset:

[![Streptavidin 100-restart CI](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/streptavidin_test.yml/badge.svg)](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/streptavidin_test.yml)
https://rmeanapa.github.io/SIMPLE_data_testing/streptavidin/

Benchmark datasets processed from end to end:

[![Run & Display SIMPLE Data Sets](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/data_testing_frce.yml/badge.svg)](https://github.com/rmeanapa/SIMPLE_data_testing/actions/workflows/data_testing_frce.yml)
https://rmeanapa.github.io/SIMPLE_data_testing/

The public unit tests are archived on Zenodo: https://zenodo.org/records/18789533

## Documentation

https://hael.github.io/SIMPLE-Cryo/ holds the tutorials, the guides, the algorithms and the command reference.

## Development and support

Development of SIMPLE is a collaboration between the Elmlund lab at the National Institutes of Health (NIH) and Susan
Lea's lab at St. Jude Children's Research Hospital. It is supported by the Anthropic AI for Science program.

## License

SIMPLE is distributed under the [GNU General Public License, version 3 or later](LICENSE), without any warranty,
including the implied warranties of merchantability or fitness for a particular purpose.
