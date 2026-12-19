# Report: SIMPLE-Cryo, the development model, a Pixi install and a new site

Run `simple_cryo_site`, unattended on dell (Oracle Linux 8.10, 24 cores, no GPU), 2026-12-18, four phases in one
session. Plan: [simple_cryo_site_and_pixi.md](simple_cryo_site_and_pixi.md); its Progress section holds the detail and
the evidence of each phase. Base: `c1d0e2a6e` with one launch difference of the maintainer's own,
`AI_notes/notes/planned/gpu_master_flow.md`, which the run did not touch and which is not part of this change.
Nothing is committed: the change is the working tree, and the driver wrote each phase's diff to
`~/agent_runs/simple_cryo_site/review/phase_N.diff`.

## 1. What was learned

- **`pixi run build` works from a fresh clone on Linux.** A copy made with `git archive` plus the working tree's
  changes (no `.git`, no `.deps`, an empty package cache, a shell without the login compilers or the maintainer's
  SIMPLE) installed its environment in 3.3 s (134 packages, 345 MB from conda-forge) and then built in 3 min 05 s on
  24 cores at a load of about 6: OpenBLAS and gtk-fortran downloaded and built, the static gate passed, the fast suites
  passed 15 of 15, the programs installed. `simple_exec prg=info_machine` and `prg=list` then run in a clean shell
  with nothing but `source build/add2.bashrc`. Verified on `linux-64` only; `osx-arm64`, `osx-64` and
  `linux-aarch64` are solved in `pixi.lock`, not built.
- **What Pixi needed beyond the plan's list:** `glib` (GTK 3's pkg-config flags name `glibconfig.h`, which `libglib`
  lacks; the first configure stopped there), `liblzma-devel` and `jbig` (otherwise CMake linked them from
  `/usr/lib64`), and on Linux `binutils` (conda-forge's compilers bring `ar`, `ld` and `nm` only under prefixed names,
  so CMake took the system's). With them nothing of the build comes from the system but glibc. Packages need glibc
  2.28 or newer.
- **The build is tied to the checkout's `.pixi/`.** CMake's install RPATH points the programs at
  `.pixi/envs/default/lib` (libgomp, libstdc++, FFTW, TIFF, curl), so no activation and no `LD_LIBRARY_PATH` are needed,
  and deleting `.pixi/` breaks the installation until the next build. The installation page says so.
- **No Pixi activation.** Pixi can source `build/add2.bashrc`, but then warns on every command that the file lacks a
  `.sh` extension; the decision's fallback applies and the page says to source the file.
- **CUDA 13.0, not 12.8 or 12.9.** `scripts/mlx_cuda_preflight.py` accepts CUDA 12.8 and 12.9 only with GCC 14 or
  older; with Pixi's GCC 15 only 13.0 qualifies (conda-forge's newest is 13.5). The `cuda` environment solves and
  installs, nvcc 13.0 compiles a kernel with the environment's g++ 15.3, and the preflight finds the toolkit, its
  runtime and cuDNN 9; an MLX build on a GPU was not possible here.
- **A flaky test in the base.** One of the run's eleven fast-gate runs failed `unit_parallel`'s
  `test_local_parts_run`: the stand-in part script of `src/utils/qsys/simple_qsys_ctrl_tester.f90` touches its
  `JOB_FINISHED` sentinel before it writes its end time, so under load three parts appear to overlap where the
  scheduler ran two. Alone and at twelve copies at once it passed 80 of 80.
- **The base site did not pass `mkdocs build --strict`**: three links of `docs/guides/train_cavg_cnn.md` left
  `docs/`. They are GitHub URLs now, and the strict build passes.

## 2. What changed, phase by phase

| Phase | Files | What | Diff |
| --- | --- | --- | --- |
| 0, base and tools | 1 | the plan: rulings R1 and R2, Progress | `review/phase_0.diff` |
| 1, Pixi | 7 | `pixi.toml`, `pixi.lock` (new), `.gitignore` (`/.pixi/`), `compile_conda.sh` (deleted), the slurm guide's activation line, the onboarding slides' Conda line, the plan | `review/phase_1.diff` |
| 2, name, development model, release 3 | 21 | `README.md` and `docs/installation.md` rewritten; `docs/guides/development_model.md` (new); every URL to `hael/SIMPLE-Cryo` in eight pages, `mkdocs.yml`, `CMakeLists.txt`, the timer's header, the slides, the triage note, the skill and its checker; release 3 removed; `scripts/house_profile.py` (labels); the plan | `review/phase_2.diff` |
| 3, the site and this report | 12 | `mkdocs.yml` (theme, palettes, features, extensions, `nav:`), `docs/stylesheets/extra.css`, `docs/index.md` rewritten, `docs/guides/quickstart.md` (new), the logo for dark grounds (new), placeholders on three more pages, the skill's `nav:` rule, the notes index, the plan, this report | `review/phase_3.diff` |

In all, 26 tracked files changed (one of them the maintainer's launch difference) and 6 are new, this report among
them.

## 3. The maintainer's steps, in order

1. Read and commit the change, without `AI_notes/notes/planned/gpu_master_flow.md` (yours, from before the run; see
   the commit message at the end).
2. Rename the repository on GitHub (Settings, Repository name: `SIMPLE-Cryo`). GitHub then redirects the old
   repository URLs, web and git, until a new repository takes the old name.
3. GitHub Pages: check that the site is served from the `gh-pages` branch, then push the commit (or run
   "Build & Deploy SIMPLE Documentation" by hand) and check that it appears at https://hael.github.io/SIMPLE-Cryo/.
4. In each checkout, point `origin` at the new name. On dell, `~/src/SIMPLE` and `~/src/SIMPLE-git` both have
   `https://github.com/hael/SIMPLE.git`:

   ```shell
   git remote set-url origin https://github.com/hael/SIMPLE-Cryo.git
   ```

   The same on the Mac, the clusters and any other machine with a clone. Workflows elsewhere that clone the old name
   (for example in `rmeanapa/SIMPLE_data_testing`, behind the README's real-data badges) keep working through the
   redirect and should move too.
5. XEMA and mlx-fortran name the old repository (from `~/src/XEMA` at `c3d36957` and `~/src/mlx-fortran` at
   `89e9246`): XEMA `README.md` line 64; mlx-fortran `README.md` lines 103 and 226, `doc/release_notes/0.1.0.md`
   line 118 and `doc/release_notes/0.1.0_announcement.md` lines 83 and 171 (the release texts are dated; whether
   to touch them is your call). Each becomes `https://github.com/hael/SIMPLE-Cryo`.
6. Decide on the old Pages URL. GitHub does not redirect `https://hael.github.io/SIMPLE/` after the rename, so links
   to it from papers and other sites will fail. A redirect page needs a site that still serves `/SIMPLE/`: a file
   `SIMPLE/index.html` with a meta refresh to the new URL in a user site repository `hael/hael.github.io` does it
   without a repository named `SIMPLE`. A new repository named `SIMPLE` would serve it too, but would end GitHub's
   redirect of the old repository URLs.

## 4. Image placeholders

Each is a dashed, hatched box with a caption that begins "Suggested image:". To fill one, replace the `<figure
class="figure-placeholder" ...>` block with the image (for example `![...](path){ width="..." }` and a `///caption`).

| Page | Suggested image | Existing file that could fill it |
| --- | --- | --- |
| `docs/index.md`, hero | a beta-galactosidase map determined by `solve3D`, rendered in ChimeraX, beside a strip of the 2D class averages it was determined from | `docs/tutorials/betagal/images/classes.jpg` and `reprojections.jpg` (the tutorial's recorded run); `docs/media/simple_tutorials/bgal/final_vol.png` and `bgal_maps.png` (the 2017 tutorial); a ChimeraX render is to be made |
| `docs/index.md`, "Why SIMPLE?" | a screenshot of the streaming interface in NICE during a session: micrographs coming in, their CTF fits, the growing class averages | none in the tree (`nice/artwork/` holds banners, not screenshots) |
| `docs/installation.md`, after "Build and install" | a terminal at the end of a first `pixi run build`: the fast gate's summary, then the installation | none; `scratch/logs/fresh_pixi_run_build.log` of this run has the text |
| `docs/guides/quickstart.md`, after the six steps | the class averages `solve2D` gives in the last step, the clearest side and top views | `docs/tutorials/betagal/images/classes.jpg` |
| `docs/tutorials/index.md` | the tutorial in four panels: a motion-corrected micrograph, extracted particles, 2D class averages, reprojections of the map | `docs/tutorials/betagal/images/micrograph.jpg`, `particles.jpg`, `classes.jpg`, `reprojections.jpg` |

## 5. Decisions taken under delegation

All are recorded with their reasons in the plan's Progress, phase by phase.

- Pixi (Phase 1): the packages above; `fftw` build `nompi*`; platforms `linux-64` and `osx-arm64` plus `osx-64` and
  `linux-aarch64` (they solved unchanged); `requires-pixi >= 0.87` (lock format 7); the tasks `configure`, `compile`,
  `gate`, `install` and `build` (the make step is `compile` because the one command is `pixi run build`); the
  compilers, `CMAKE_PREFIX_PATH` and Python named in `configure`, so that a Homebrew `gfortran-16` cannot be picked
  on a Mac; `FORTLS=OFF`; NICE as a feature in the default environment (`pixi run build-nice`); the `cuda`
  environment with `cuda-version 13.0`, `cuda-nvcc`, `cuda-libraries-dev` and `cudnn 9` (2.0 GB, against 2.6 GB for
  the `cuda-toolkit` metapackage with its profilers) and no CUDA system requirement (Pixi 0.87 deprecates the table;
  SIMPLE's preflight checks the driver); no activation; macOS's GPU route keeps Homebrew's `mlx-c` (conda-forge has
  none for `osx-arm64`).
- The pages (Phase 2): the development model is a page of its own; the README loses its ASCII banner (it spelt SIMPLE
  above a SIMPLE-Cryo heading) and its shields; the optional Conda sentence of decision 5 is not written (decision
  13's check would report it); options reach Pixi as `pixi run configure -D<option>` (Pixi drops arguments on
  `pixi run build`); the installation page was compared with the old one by a separate reviewer (no fact lost, three
  corrections applied).
- The checks (Phase 2): decision 13's labels live in `scripts/house_profile.py` (`HUMAN_LABELS`): `human_docs`
  applies them to `docs/` in the static gate on every push, and `check_docs_site.py` applies the same labels to
  `README.md`, which `human_docs` does not read. A third label, the old repository name, follows the house rule that
  a rule reading can check gets its check.
- The site (Phase 3): six tabs; the palette's values; the logo for dark grounds and its use in the header; the site
  name shown in the header; the home page's sections, its references given by what they describe and their DOI (no
  titles or authors are in the tree), "getting help" pointing at the repository rather than an issue tracker; the
  placeholders' places.

## 6. Deviations from the plan

- Files outside the file table: one, `scripts/house_profile.py`, given a row first (ruling R3), Phase 2.
- `AI_notes/notes/planned/optional_gtk_build.md` keeps its two `compile_conda.sh` lines (Phase 1): they are that
  plan's file table and Progress for its work of 2026-11-30, so a record of what it changed.
- Decision 4 named the composite task `build` and a step `build`; the step is `compile`.
- Decision 4 allowed CUDA 12.8, 12.9 or 13.0; only 13.0 fits GCC 15 (section 1).
- Decision 13 asked for two labels; the check holds three (the old name), and `v3b<n>` covers the old banner.
- The plan's exit search, `rg ... 'hael/SIMPLE([^-]|$)'`, skips hidden folders such as `.github/`; it was also run
  with `--hidden`, which found nothing more.
- Decision 9 asks for screenshots of the site; they were taken with no network, so the web font is the system's and
  equations show as TeX (section 7).
- Expected effects that did not occur: none of the plan's stops fired; the Pixi failure clause of section 6 was not
  needed.

## 7. Evidence against the baseline

| Check | Base | End |
| --- | --- | --- |
| `scripts/check_tree.sh` | passed, 20 checks, ledger 1064 | passed, 20 checks, ledger 1064 |
| `check_docs_site.py` | 0 problems | 0 problems, with the URL, `nav:` and README checks |
| `mkdocs build --strict` | 3 warnings (links out of `docs/`), aborted | no warning, 58 pages |
| fast gate in the Pixi environment | not available | 15 of 15 in the fresh copy and in the repository (one race failure in eleven runs, section 1) |
| `git grep` for `hael/SIMPLE` outside dated records | 46 lines in 16 files, plus 4 in `.github/` | only the plan and this report, which describe the rename |
| release 3 and Conda on the pages | README badge, section, tarball; the slurm guide's `conda activate` | `conda-forge` only, the channel's name |

The new checks were shown to fail: `human_docs` on the unchanged pages (19 old URLs) and on a planted page (Conda and
release 3); `check_docs_site.py` on the unchanged README (12 lines) and on planted cases (a `nav:` leaving out a page,
a missing link target, a README with each label); the strict build on a page left out of the `nav:`. Every plant was
removed. The built HTML was checked by a script (tabs, cards, palettes, logo variants, the five placeholders), and
screenshots of four pages in both schemes are in `~/agent_runs/simple_cryo_site/scratch/keep/screens/`.

The last runs, on the final tree at load 0.15 (logs under `~/agent_runs/simple_cryo_site/scratch/logs/`):
`check_tree_final.log` (passed, 20 checks, ledger 1064), `check_docs_site_final.log` (0 problems),
`mkdocs_strict_final.log` (strict build without a warning), `html_checks_final.log` (23 checks, none missed), and
`rg_urls_final.log` (the old name only in this plan and this report, which describe the rename, and in
`AI_notes/notes/completed/phase5_workflow_gates_and_nightly_runner_handover.md`, a dated record).

## 8. Left open

Unverified in the Linux run. The Apple silicon follow-up is below.

- The macOS build through Pixi (`osx-arm64`): solved only. The page asks for Apple's Command Line Tools and, on Apple
  silicon, Homebrew's `mlx` and `mlx-c`; that conda-forge's GCC 15 links with Homebrew's mlx-c as Homebrew's GCC does
  is untested. `osx-64` and `linux-aarch64` likewise.
- The `cuda` environment on a GPU host: a CUDA build of MLX and SIMPLE. Two things to watch: conda-forge puts the CUDA
  headers in `$CONDA_PREFIX/targets/x86_64-linux/include`, while mlx-fortran links `<toolkit>/include` for MLX's
  run-time compiler, the toolkit being the parent of the run-path folder that holds `libnvrtc`; and `cuda-nvcc`
  brings the conda compilers' activation (`CFLAGS`, `LDFLAGS`, `NVCC_PREPEND_FLAGS`), which a first configure takes in.
- `simple_viewer` from a Pixi build: Pixi skips gtk3's and gdk-pixbuf's post-link scripts by default
  (`run-post-link-scripts`), which may leave the image loaders' cache unwritten.
- The site with its web font and MathJax (the screenshots had no network), and on a phone-sized screen.
- The GitHub side: the rename, Pages at the new URL, whether the issue tracker is open (then "Getting help" can link
  it), the README's badges after the rename.

Proposed follow-ups:

- A Pixi job in CI: `pixi run build` on `ubuntu-latest` and `macos-latest` (for example with
  `prefix-dev/setup-pixi`), which would verify the macOS route on every change of `pixi.toml` or `pixi.lock`, and a
  monthly `pixi update`.
- Zensical: specter builds with it, and MkDocs Material 9.8.3 prints that it reaches end of life on 2027-05-05 with
  Zensical as its successor. A trial build of this `mkdocs.yml` with Zensical would show what carries over; the run
  had no network to try it.
- The deploy workflow could run `mkdocs build --strict` before `gh-deploy`, so that a broken link fails the push
  rather than reaching the site.
- Fix the race in `simple_qsys_ctrl_tester.f90`: the stand-in part writes its end time before it touches its
  sentinel.
- Warnings the Pixi build shows that are not this change's: CMake 4.5's CMP0225 on the gtk-fortran
  `ExternalProject_Add` (`cmake/Dependencies.cmake`); binutils 2.46's "requires executable stack" for
  `json_value_module`, `simple_stream_stage_pool2D` and `simple_commanders_cavgs`; the unused `has_search_input` in
  `simple_strategy3D_inplane_tester.f90`.
- The skill `simple-docs-site` could name the README labels of `check_docs_site.py` in its Check section (beyond ruling
  R4, so only proposed), and `AGENTS.md` could name `pixi run build` beside the `compile_*.sh` scripts.
- Fill the five placeholders (section 4).

Where things are on dell: Pixi 0.87.0 at `~/.pixi/bin/pixi` (ruling R2; it stays, 73 MB); the run's package cache
`~/agent_runs/simple_cryo_site/scratch/keep/pixi_cache` (4.5 GB, deletable); the repository copy's environment and
build (`.pixi/` 1.5 GB, `build/` 1.6 GB); 1.8 MB of Pixi's index under `~/.cache/rattler`.

### Apple silicon follow-up

On `84819d59e` the Pixi executable aborted before `main` in the STAR label initializer. Pixi's G++ 15.3 uses
libc++ headers that select the Apple silicon string layout only under Clang. Selecting that layout for GNU C++
with libc++ fixed the reproducer. Resolving the mlx-c package symlink also kept Homebrew's shared library
directory out of the search path for Pixi's FFTW, TIFF and GTK.

The next failure was a deadlock in `unit_parallel suite=openmp_loops`. Pixi's `libgomp.dylib` resolves to LLVM
libomp. The loop-start lock for GNU libgomp blocked the team there. Linking the same test without the lock passed
all six checks. The initial fix checked the resolved library in CMake. The fast gate also propagates a failed CTest process even
when the timing report is incomplete. The original interrupted run had counted only the 14 passing entries.

With the fixes, `pixi run build` passed all 15 fast suites and installed with MLX and GTK enabled. In a clean
shell with only `build/add2.bashrc` sourced, `prg=list`, `prg=info_machine` (Metal) and `prg=print_ui_json`
worked. The 167-program registry matched the Homebrew build byte for byte. This used the existing Pixi
environment and dependency caches. A separate build verified gtk-fortran with an empty GTK cache.

### CUDA activation follow-up

The MLX preflight honours an explicit `CUDA_HOME` before searching for `nvcc`. An inherited path to a
missing toolkit stopped configuration. With the variable unset, a site module could still win the search.
The `cuda` feature now sets `CUDA_HOME` to `$CONDA_PREFIX` during activation. The default environment and
native builds retain the caller's settings.

The offline activation test failed with the original manifest and passed with the change. On Linux the
preflight selected the same Pixi CUDA 13.0, cuDNN 9.26.0 and GCC 15.3.0 on Blackwell with a stale
`CUDA_HOME` and with it unset. The test used the existing lock file.

### Compiler selection and run paths

On `d27192aee` the macOS Pixi build selected Clang but passed GFortran's `-nodefaultrpaths` to Clang
in the global linker flags. CMake reported missing threads because Clang rejected the option in its
link probes. The proposed shell expression `${SIMPLE_CMAKE_ARGS:-}` also reached CMake literally under
Pixi 0.87. The shared configure command expands `$SIMPLE_CMAKE_ARGS` directly. On macOS it caches the
Fortran flag and links with the installed run paths so installation can preserve the signatures.

Activation selects the compiler drivers for tasks and shells. Clang owns C and C++ on macOS, so the
private libc++ layout override is gone. GFortran still pulls in GCC. The lock change removed G++
and its implementation package on the two Mac platforms. The Apple silicon shim checks the loaded
OpenMP runtime itself. The library filename no longer determines whether the shim is compiled.

On a fresh configure, GTK was found but its include paths were empty. Fontconfig requires `expat.pc`,
which the transitive `libexpat` package omits. Adding `expat` at the locked library version restored
`pkg-config --cflags gtk+-3.0` and CMake's `GTK3_INCLUDE_DIRS` without upgrading any packages.

Homebrew's `opt/mlx-c` is used only when it resolves to the package selected by the library. The loader
trace showed Pixi's FFTW, TIFF and LLVM OpenMP, and two libc++ libraries, Pixi's and Apple's. SIMPLE
calls MLX through the C interface. The two runtimes remain a consideration if C++ objects ever cross
that boundary.

The static gate no longer invokes Pixi. An offline check ran the actual configure task against a CMake
probe for the four default platforms and Linux CUDA, with stale compiler and CUDA paths inherited.
Both build-test suites passed with `TMPDIR` unset and with a path containing spaces.

The locked Apple silicon build with mlx-fortran `a3a0679` passed all 15 fast suites. All seven
installed executables matched the build outputs byte for byte and passed signature verification.
Reconfiguring through Make outside Pixi left the link command unchanged. The installed test executable
passed six OpenMP loop checks with LLVM and 14 Metal polar device checks. A native GNU build passed
the six loop checks with libgomp. The UI JSON parsed with 167 programs. A Linux GPU build that
compiles MLX from scratch remains unverified.

## 9. The tree against the base

`git status --porcelain` at the end of Phase 3:

```text
 M .github/skills/simple-docs-site/SKILL.md
 M .github/skills/simple-docs-site/scripts/check_docs_site.py
 M .gitignore
 M AI_notes/notes/README.md
 M AI_notes/notes/planned/gpu_master_flow.md
 M AI_notes/notes/planned/nightly_suite_triage.md
 M AI_notes/notes/planned/simple_cryo_site_and_pixi.md
 M CMakeLists.txt
 M README.md
 D compile_conda.sh
 M docs/algorithms/single/atomic_density_model.md
 M docs/algorithms/single/atomicity_prior.md
 M docs/guides/git.md
 M docs/guides/index.md
 M docs/guides/set_up_claude_code.md
 M docs/guides/slurm.md
 M docs/guides/train_cavg_cnn.md
 M docs/index.md
 M docs/installation.md
 M docs/media/for_developers/onboarding/SIMPLE_developer_onboarding_slides.md
 M docs/stylesheets/extra.css
 M docs/tutorials/betagal/index.md
 M docs/tutorials/index.md
 M mkdocs.yml
 M scripts/house_profile.py
 M src/utils/runtime/simple_timer.f90
?? AI_notes/notes/planned/simple_cryo_site_and_pixi_report.md
?? docs/assets/images/SIMPLE_logo_on_dark.png
?? docs/guides/development_model.md
?? docs/guides/quickstart.md
?? pixi.lock
?? pixi.toml
```

`git diff --stat` (tracked files; the new ones above are not counted):

```text
 .github/skills/simple-docs-site/SKILL.md           |  21 +-
 .../simple-docs-site/scripts/check_docs_site.py    |  84 ++-
 .gitignore                                         |   2 +
 AI_notes/notes/README.md                           |   1 +
 AI_notes/notes/planned/gpu_master_flow.md          |  52 +-
 AI_notes/notes/planned/nightly_suite_triage.md     |   4 +-
 .../notes/planned/simple_cryo_site_and_pixi.md     | 251 +++++++-
 CMakeLists.txt                                     |   2 +-
 README.md                                          | 253 ++------
 compile_conda.sh                                   |  45 --
 docs/algorithms/single/atomic_density_model.md     |   8 +-
 docs/algorithms/single/atomicity_prior.md          |   4 +-
 docs/guides/git.md                                 |   2 +-
 docs/guides/index.md                               |   4 +
 docs/guides/set_up_claude_code.md                  |   8 +-
 docs/guides/slurm.md                               |   2 +-
 docs/guides/train_cavg_cnn.md                      |   4 +-
 docs/index.md                                      | 182 ++++--
 docs/installation.md                               | 716 ++++++++++++---------
 .../SIMPLE_developer_onboarding_slides.md          |   6 +-
 docs/stylesheets/extra.css                         |  86 ++-
 docs/tutorials/betagal/index.md                    |   4 +-
 docs/tutorials/index.md                            |   8 +-
 mkdocs.yml                                         | 117 +++-
 scripts/house_profile.py                           |   9 +
 src/utils/runtime/simple_timer.f90                 |   2 +-
 26 files changed, 1209 insertions(+), 668 deletions(-)
```

The plan's line count grows with its Phase 3 entry after this was taken.

## 10. Commit message

Add the paths by name, all of section 9 but `AI_notes/notes/planned/gpu_master_flow.md`; the deletion of
`compile_conda.sh` is staged with `git add compile_conda.sh` (or `git rm`).

```text
Call the project SIMPLE-Cryo, install it with Pixi and rebuild the site

The repository, the site and every URL say SIMPLE-Cryo (hael/SIMPLE-Cryo,
hael.github.io/SIMPLE-Cryo); the program, its commands and its files keep
the name SIMPLE.

pixi.toml and pixi.lock take GCC 15, CMake, FFTW, TIFF, GTK 3, Python 3.12
and binutils from conda-forge for linux-64, osx-arm64, osx-64 and
linux-aarch64. `pixi run build` configures, compiles, runs the fast gate
and installs into build/; `pixi run build-nice` adds NICE; the cuda
environment brings CUDA 13.0 and cuDNN 9. Built and gated on Linux from a
fresh copy; macOS and CUDA are solved, not built. compile_conda.sh goes.

The pages say that SIMPLE is developed in master by continuous integration
and delivery, and recommend pulling master (docs/guides/development_model.md).
Release 3's badge, section and tarball go. README.md and
docs/installation.md are rewritten, Pixi first, the build without Pixi kept.

The site has six tabs from an explicit nav, the colours of the logo on a
white page (one light scheme), a home page of card grids, a quickstart, and
five placeholders that suggest images.

human_docs reports release 3, Conda and the old repository name on a page
through the profile's HUMAN_LABELS; check_docs_site.py applies them to
README.md and checks the new URLs and that the nav lists every page; the
strict build fails on a page the nav leaves out.
```

## 11. After the run: the maintainer's review on the Mac (2026-12-18)

- The site was served on the Mac with network: the strict build passes, MathJax renders the equations, the tabs,
  the install page's content tabs and the phone layout work.
- The wordmark was unreadable at the header's height: the header now shows the site name alone
  (`docs/stylesheets/extra.css`); the wordmark stays on the home page and on the menu's blue band on narrow screens.
- Hans: "We need a white background for SIMPLE, always had a white background." The dark scheme, its toggle and the
  home page's dark logo variant are gone; the site has one light scheme on white (`mkdocs.yml`, `extra.css`,
  `docs/index.md`). `SIMPLE_logo_on_dark.png` stays for the menu's blue band.
- Hans: the preprint on SIMPLE as a methods environment (SSRN 6234381) "was never published" and "cannot be a
  hyperlink anywhere". The home page's link becomes plain text and its reference entry is removed; the profile's
  `HUMAN_LABELS` gains `unpublished`, so `human_docs` (pages) and `check_docs_site.py` (README) reject it, both shown
  to fail on a planted link. The page published from the old tree still carries the link until the next deploy.
- The browser tab's icon was the wordmark shrunk to 32 x 32. Hans: "It needs to be our SIMPLE S from the GUI."
  `docs/assets/images/SIMPLE_favicon.png` is now a copy of NICE's `nice/nice_lite/static/images/square_logo.png`
  (64 x 64), the icon of the GUI's login page; `mkdocs.yml` is unchanged.
- Hans: the home page cites the SINGLE paper, "only the Science Advances 2021" (Reboul et al., 7(5), eabe6679,
  doi:10.1126/sciadv.abe6679): a reference entry and a link from the nanoparticle card.
- Hans: "We should not mention co-arrays anywhere in here. The co-arrays will most likely go away." Removed from
  the development-model page (the nightly coarray builds), the `update_project` page (the `coarray` queue system)
  and the onboarding slides (`USE_COARRAYS`); the profile's label `coarray` keeps the word off the pages and the
  README, shown to fail on planted mentions. The code, `compile_coarrays.sh` and the nightly CI builds are unchanged.
- Hans wants the site "really easy to get to" from the README: the README opens with the logo linked to the site, a
  centred bold link to it and a documentation badge beside the build and test badges.
- The orange permalink mark (¶) after each heading stood out ("a massive return character"): `toc` no longer adds it;
  the table of contents still links every heading.
