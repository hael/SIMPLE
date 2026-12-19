# SIMPLE Git Repo Onboarding

Developer orientation: map, docs, wiki, and build environment

May 21, 2026

![](../../../assets/images/SIMPLE_logo.png){width=72%}

# What SIMPLE Is

- High-performance cryo-EM image processing and reconstruction platform.
- Turns movies, micrographs, and particle images into 2D class averages, 3D reconstructions, symmetry analysis, and structural models.
- Supports batch workflows, streaming pipelines, single workstations, and distributed HPC environments.

# First Pass Through the Repo

- `README.md`: project purpose, installation flow, release links, and update notes.
- `src/`: Fortran library and domain implementation.
- `production/`: executables plus executable tests.
- `scripts/`: generated runtime helpers, install helpers, and utility scripts.
- `nice/`: NICE Django GUI, classic batch GUI, stream GUI, and local launcher support.
- `AI_notes/`: the record the agents and the maintainer keep: policies, code map, one note per piece of work.
- `docs/`: MkDocs website pages, installation, user and developer guides, release notes, site assets,
  and the [beta-galactosidase tutorial](../../../tutorials/betagal/index.md).
- `build/`: generated local build artifacts; useful for inspection, not source.

# Mental Model

- Infrastructure and platform services sit at the base: definitions, I/O, external libraries, system wrappers.
- Domain objects and numerical engines live in the middle: images, volumes, orientations, projects, CTF, motion, search, reconstruction, filtering.
- Commanders orchestrate workflows: they parse typed parameters, assemble context, dispatch strategies, and update project state.
- Executables are thin entry points around SIMPLE, SINGLE, stream, private, and test workflows.
- GUI code is a launcher, monitor, and project browser around the Fortran executables.

# Architecture at a Glance

![](../layered_arch/old/layered_arch.png){height=82%}

# Codebase Map Is Your Index

- Start with `AI_notes/specification/fortran-indexes/module_index.md`.
- Use it to find module ownership before searching manually.
- It names major directories, executable entry points, commanders, strategies, tests, GUI utilities, and queue-system utilities.
- Treat its vocabulary as the shared map: `builder`, `parameters`, `commander`, `strategy`, `sp_project`, `image`, `volume`, `ori`, `oris`.

# Developer Docs in `AI_notes/`: Start Here

| Folder | What New Developers Get |
| --- | --- |
| `README.md` | The map of the record: what is where, and what to read before changing what. |
| `specification/` | The generated code base map and Fortran indexes, the glossary, the register of the rules SIMPLE shares with XEMA and mlx-fortran. |
| `policies/` | Scientific and architectural policies: `refine3D`, `solve2D`, nonuniform filtering, automasking, interpolation, persistent workers, sigma, picking, fractional updates. |
| `notes/` | One note per piece of work, in `planned/`, `completed/` or `rejected/`, indexed in `notes/README.md`. |
| `guides/` | How work is done here: plans for agents, autonomous runs, test handoffs. |

# More Developer Resources

| Folder | What To Use It For |
| --- | --- |
| `docs/algorithms/` | The method, one page per algorithm, as the website shows it. |
| `docs/guides/` | Short recipes for git, gdb, Fortran debugging and SLURM arrays, and the developer guides. |
| `docs/media/` | Slides, diagrams and logos, kept off the website. |

# Build & Compilation Environment

- Current checkout is CMake-first: root `CMakeLists.txt` is the entry point and exports `compile_commands.json`.
- This checkout requires CMake 3.25+ and GCC/GFortran 14+ in the active CMake path.
- Required dependencies include Fortran OpenMP, FFTW3, TIFF/JPEG/ZLIB and libcurl. NICE also needs Python and Django.
- Builds include tests by default (`BUILD_TESTS=ON`). Pass `--exclude-tests` to `compile_*.sh` to omit them. The default install prefix is under `build/`.
- Enable NICE with `NICE=ON`. The GPU route (`USE_MLX`) defaults to on for Apple silicon and Linux with NVIDIA's driver.

```bash
mkdir build
cd build
cmake ..
cmake --build . --parallel
cmake --install .
```

# Build Scripts You Will See

- `compile_clean.sh`: clean release-style build.
- `compile_debug.sh`: debug build.
- `compile_gui.sh`: NICE-enabled build.
- `pixi.toml` (`pixi run build`): a Pixi workspace that takes GCC/GFortran, FFTW, TIFF, JPEG, GTK, Python, and CMake from conda-forge, then builds, tests, and installs.
- For a headless cluster, load the site's compiler modules and run `./compile_clean.sh --exclude-gtk --exclude-archopt`.
- Each script checks the source tree before compilation and runs the fast tests before installation. `--exclude-tests` keeps the source checks and omits building and running tests.
- After install: source `build/add2.bashrc`, or add `build/bin`, `build/scripts`, and `SIMPLE_PATH` manually.

# Wiki, CI, and Team Workflow

- Repo: <https://github.com/hael/SIMPLE-Cryo>
- Wiki: <https://github.com/hael/SIMPLE-Cryo/wiki>
- CI: GitHub Actions build/test workflow is linked from `README.md`.
- Use local `/doc` for implementation-level guidance; use the wiki for project-level orientation.
- Before changing scientific behavior, read the nearest policy or refactoring note.
- For new command-line parameters, add typed support through `src/main/simple_parameters.f90` and downstream `params%...` usage.
- Add or run the closest tests as described in `AI_notes/policies/test_environment_policy.md`: `./compile_debug.sh` runs the fast gate; `simple_test_exec test=unit_<area> suite=<sub-suite>` runs one sub-suite.

# Suggested First-Day Path

1. Build once with manual CMake or the closest helper script.
2. Read `README.md`, `AI_notes/specification/fortran-indexes/module_index.md`, and the relevant developer guide.
3. Trace one command from `src/main/ui` to commander, strategy/domain code, and project output.
4. Keep `AI_notes/policies/` open when touching scientific behavior.
5. Use `docs/guides/` for day-to-day mechanics: git, gdb, Fortran debugging, SLURM.
