# SIMPLE-Cryo: the name, the development model, a Pixi install and a new site

Status: planned, for one unattended `arun` run on dell (run `simple_cryo_site`). Written 2026-12-18 on the Mac
against master `5a218c85d`; nothing is pinned (the run starts from the head it is launched with and records it).

## 1. What the maintainer asked for (2026-12-18)

1. The repository is renamed `SIMPLE-Cryo`, because "SIMPLE means nothing to the uninitiated". The GitHub rename is
   the maintainer's, in the repository's settings. This plan changes what the tree says.
2. The pages for people say that SIMPLE is developed by continuous integration and continuous delivery, and that
   users are recommended to pull `master`, the branch it is developed in. Pulling `master` gives the latest
   developments, not unstable code. A release branch will come later, not now.
3. No Conda instructions. Installation goes through Pixi (https://pixi.prefix.dev/latest/). Release 3 is not called
   the stable one: it no longer exists, and the standard build pulls `master`.
4. The published documentation is reformatted to mirror the presentation of https://joelyeois.github.io/specter/,
   with placeholders that suggest images.

The maintainer's answers to the preparation's questions (2026-12-18):

- Name: "Title only". The repository, the site title, the README's heading and every URL say SIMPLE-Cryo. Prose keeps
  "SIMPLE" for the program; commands (`simple_exec`), code and file names are unchanged.
- Pixi on dell: "Yes, install it". The run installs Pixi under `~/.pixi` of the run's account with the official
  installer and verifies the Linux build through Pixi.
- Pixi scope: "pixi.toml, drop Conda". A `pixi.toml` at the root supplies compilers and libraries from conda-forge,
  with tasks; `compile_conda.sh` and every Conda instruction go. The manual apt/Homebrew route stays as a fallback.
- Site look: "Colours from SIMPLE's logo". The structure of the specter site (top tabs, centred hero, icon card
  grids, light and dark following the system) with a palette taken from the SIMPLE logo; an explicit `nav:` in
  `mkdocs.yml` and the matching edit of the skill `simple-docs-site`.

## 2. What the preparation found (master `5a218c85d`)

- `README.md` opens with an ASCII banner ending `v3b1`, a version badge `3.0.0`, a "Release" section calling v3.0.0
  the stable release with a tag link, and a "Standard build" whose first route unpacks `SIMPLE-3.0.0.tar.gz`. Its
  "Updating" section runs `git stash` and `git stash clear`. `CMakeLists.txt` says `VERSION 4.0.0`.
- `docs/installation.md` (432 lines) already follows `master`, lists apt and Homebrew routes, and points at
  "GitHub Releases" for a published release. `docs/index.md` lists "Releases" among the project resources.
- Conda: `compile_conda.sh` (a `conda create` of gcc/gfortran 15.2, fftw, libtiff, jbig, jpeg, gtk3, pkg-config,
  python 3.10, cmake into `build/simple-conda`, then a NICE build); `docs/guides/slurm.md` line 52
  (`# conda activate <environment>` in a batch script); `docs/media/for_developers/onboarding/SIMPLE_developer_onboarding_slides.md`
  line 85. Other hits of "conda" are words like "secondary".
- `hael/SIMPLE` or `hael.github.io/SIMPLE` appear in `README.md`, `mkdocs.yml` (`site_url`, `repo_url`,
  `repo_name`), `CMakeLists.txt` (`HOMEPAGE_URL`), `src/utils/runtime/simple_timer.f90` (a header comment that also
  says `SIMPLE v3.0`), nine pages under `docs/`, the onboarding slides, the skill `simple-docs-site` and its checker
  `.github/skills/simple-docs-site/scripts/check_docs_site.py` (the regular expression `URL` matches
  `https://github.com/hael/SIMPLE/(blob|tree)/master/`), the planned note `nightly_suite_triage.md`, and one
  completed note (a dated record, left as written). Outside this repository: the READMEs of XEMA and mlx-fortran and
  two mlx-fortran release texts; they are not this run's.
- The site: MkDocs Material, no `nav:` (the sidebar is the directory tree), `use_directory_urls: false`, logo
  `docs/assets/images/SIMPLE_logo.png` (2045 x 306, a network of blue, yellow and orange nodes on white),
  `docs/stylesheets/extra.css` hides the header title. Deployed by `.github/workflows/docs_build_and_deploy.yml`
  with `pip install mkdocs-material pymdown-extensions` and `mkdocs gh-deploy --force` on pushes to `master` that
  touch `docs/**` or `mkdocs.yml`.
- The specter site (read 2026-12-18; built with Zensical from a Material `mkdocs.yml`): theme features
  `navigation.tabs`, `navigation.tabs.sticky`, `navigation.top`, `navigation.indexes`, `navigation.footer`,
  `content.code.copy`, `content.code.annotate`; two palettes keyed by `prefers-color-scheme` with a toggle; extensions
  `admonition`, `attr_list`, `md_in_html`, `tables`, `toc` with permalinks, `pymdownx.details`, `pymdownx.tabbed`
  (alternate style), `pymdownx.superfences`, `pymdownx.highlight`, `pymdownx.blocks.caption`, `pymdownx.arithmatex`,
  `pymdownx.emoji` (Material and Octicons icons). Tabs: Home, Get started (Overview, Quickstart, Installation, Basic
  examples), User guide, Theory, Reference. The home page: a centred logo with light and dark variants, a one-line
  tagline, a centred hero figure with a caption, then three sections of four `grid cards`, each card an icon, a bold
  title, a sentence and an arrow link (`Why SPECTER?`, `Get started`, `Go further`), then getting help, licence and
  references with DOIs. No badges on the home page.
- dell (Oracle Linux 8.10, glibc 2.28): no Pixi, `python3` is 3.6, `/usr/bin/python3.12` exists, conda-forge and
  pixi.sh are reachable over HTTPS, no GPU. The house gate needs Python 3.7 or newer.

## 3. Decisions

1. **Name.** "SIMPLE-Cryo" is the repository's and the site's name; "SIMPLE" stays the program's name in prose. The
   site's `site_name` is `SIMPLE-Cryo`; the README's heading is `# SIMPLE-Cryo` followed by one sentence that says
   what it is (single-particle cryo-EM and nanoparticle electron microscopy, from movies to maps). Every URL moves:
   `github.com/hael/SIMPLE` to `github.com/hael/SIMPLE-Cryo`, `hael.github.io/SIMPLE` to
   `hael.github.io/SIMPLE-Cryo`, `SIMPLE.git` to `SIMPLE-Cryo.git`, and a `cd SIMPLE` after a clone to
   `cd SIMPLE-Cryo`. `project(SIMPLE ...)` in CMake, `SIMPLE_PATH`, executables and source names do not change.
2. **Development model.** One short section, written once for people and linked from the README, the home page and
   the installation page: SIMPLE is developed in `master` by continuous integration and delivery; every push runs
   the static gate, and the build and the fast test gate run in CI; users are recommended to clone and pull
   `master`, which is how they get the latest developments; a release branch will be offered later. It names no
   date and promises no release. Its home is a page `docs/guides/development_model.md` (or a section of
   `docs/installation.md`, if the run finds that reads better), with the README carrying three sentences and a link.
3. **Release 3.** Removed from the living pages: the README's banner version, its version badge, its "Release"
   section and the tarball route; the installation page's pointer to GitHub Releases; the home page's "Releases"
   resource line. The public unit tests on Zenodo stay (they are data, not a release). The historical release notes
   under `docs/release_notes/` and the 2017 tutorials under `docs/media/` stay as they are. The header comment of
   `simple_timer.f90` loses `v3.0` and gets the new URL.
4. **Pixi.** A `pixi.toml` at the repository root (workspace manifest, channel `conda-forge`, platforms `linux-64`
   and `osx-arm64`; `osx-64` and `linux-aarch64` only if their solve succeeds unchanged). Dependencies: GNU
   compilers 15 (C, C++, Fortran), `cmake` at least 3.25, `make`, `perl`, `git`, `pkg-config`, `fftw`, `libtiff`,
   `libjpeg-turbo`, `zlib`, `libcurl`, `gtk3`, and Python 3.12 (inside NICE's 3.10 to 3.13 window). Tasks:
   `configure`, `build`, `gate`, `install`, and a task that runs all four in order (the README's one command, for
   example `pixi run build`), with the CMake flags the installation page documents (`FORTLS=OFF` unless the run
   finds the language server works in the environment, compilers and `CMAKE_PREFIX_PATH` from `$CONDA_PREFIX`).
   An environment or feature for NICE, and one for the CUDA route on `linux-64` (CUDA toolkit 12.8, 12.9 or 13.0
   and cuDNN 9 from conda-forge) if it solves; on `osx-arm64` the MLX route uses what the build finds (conda-forge's
   `mlx` and `mlx-c` if they exist there and the build accepts them, Homebrew otherwise); the run records which.
   The activation sets nothing beyond what `add2.bashrc` sets (`SIMPLE_PATH`, `PATH`, `SIMPLE_QSYS`), and only if
   the run finds a way that does not hide the generated file; otherwise the page says to source `build/add2.bashrc`.
   `pixi.lock` is committed (Pixi's practice: a fresh clone installs what was tested; `pixi update` refreshes it).
   `.pixi/` is added to `.gitignore`. Python that the build or gate runs still needs nothing newer than 3.7.
5. **Conda removed.** `compile_conda.sh` is deleted (with `rm`; its role passes to `pixi.toml`). The slurm guide's
   batch script activates the Pixi environment instead (`eval "$(pixi shell-hook --manifest-path <checkout>/pixi.toml)"`
   or the form the run verifies). The onboarding slides' line names `pixi.toml`. No page mentions Conda, Anaconda or
   Mamba afterwards, except to say in one sentence that Pixi installs conda-forge packages without a Conda
   installation, if that helps a reader who knows Conda.
6. **Installation page.** Pixi first and short: install Pixi (the one-line installer, with a link), clone `master`,
   `pixi run build`, source the environment, check with `simple_exec prg=list`; then updating (`git pull --ff-only`
   and the same task; no `git stash`). Platform differences in content tabs (Linux / macOS). The manual route
   (apt and Homebrew, the requirements table, custom compilers, build options, GTK-less, GPU route, NICE, offline,
   FFTW from source) follows under one heading for people who build without Pixi, rewritten to read as one text.
   Admonitions for the few warnings that matter.
7. **README.** For a visitor on GitHub, short: name and one-sentence description, the build and test badges, what
   it does (a few lines), "Install" (the Pixi commands and a link to the installation page), the development model
   (decision 2), documentation link, who develops and supports it, licence. The restart and benchmark dataset badges
   stay. Emoji headings go; the ASCII banner goes or loses its version (the run picks one and says which).
8. **The site's structure.** `mkdocs.yml` gets an explicit `nav:` with five tabs, in the specter order:
   *Home*; *Get started* (installation, quickstart, the development model, tutorials); *User guide* (the user-facing
   guides of `docs/guides/`); *Algorithms* (the chapters, landing page `docs/algorithms/README.md`); *Reference*
   (commands, release notes). The developer guides (git, debugging, gdb, Claude Code, GUI onboarding, memory
   estimator if it is a developer page) go in a sixth tab *Develop*, or a section of the user guide if the run finds
   six tabs crowd the bar. `docs/guides/index.md` already separates users' and developers' guides: follow its split.
   A quickstart page `docs/guides/quickstart.md`: the shortest path from an installed SIMPLE to a first result on
   the tutorial's data, pointing into the beta-galactosidase tutorial rather than copying it. The folder layout of
   `docs/` does not change (the checks `doc_layout` and `human_docs` hold it); no new top-level entry under `docs/`.
   Every page under `docs/` (outside `media/`) is in the `nav:`; `mkdocs build --strict` reports a page left out.
9. **The site's look.** Theme features as specter's list (decision source: section 2) plus `search.suggest`; two
   palettes keyed by `prefers-color-scheme` with a toggle; the colours set as CSS variables in
   `docs/stylesheets/extra.css` from the logo (its blue for primary, its orange for accent; yellow only for
   highlights if at all), checked for contrast against white and against Material's slate. Default fonts. The home
   page `docs/index.md` follows specter's order: centred logo (a variant that reads on the dark background, made by
   the run from the existing PNG with a transparent background if a tool on the machine can, otherwise a placeholder
   and the light logo on a light panel), the tagline, a centred hero figure (placeholder), then `Why SIMPLE?`,
   `Get started` and `Go further` as four-card grids with Material icons and arrow links, then how it is developed
   (decision 2, two sentences and a link), getting help, licence, and the references with DOIs the current home
   page cites. Content tabs, admonitions and code-copy buttons where they help a page; the algorithm chapters keep
   their outline and their text.
10. **Image placeholders.** A placeholder is a figure block with a CSS class (for example `figure-placeholder`) that
    draws a dashed, captioned box of the intended size, with the caption starting "Suggested image:" and saying what
    the image shows and where it could come from (for example the tutorial's 2D class averages, a solve3D map in
    ChimeraX, the streaming GUI). No placeholder says `TODO` (the check `human_docs`). The home page gets the hero
    and at most one figure a card section; the installation, quickstart and tutorials landing pages at most one each.
    The report lists every placeholder with its page, its suggestion and the existing file that could fill it, if
    one exists in the tree (`docs/tutorials/betagal/images/`, `docs/media/`).
11. **Generator.** MkDocs Material stays (the deploy workflow does not change but for any extension the new
    `mkdocs.yml` needs that `pymdown-extensions` and `mkdocs-material` do not already provide; none is expected).
    Zensical, which builds specter, is named in the report as an option, not adopted.
12. **The skill and the checker.** `simple-docs-site` is updated with the maintainer's approval of 2026-12-18 (the
    site-look answer): the site's URL, `mkdocs.yml` now has a `nav:` and a new page gets a line in it as well as on
    its landing page, the link rule's base URL. `check_docs_site.py`'s `URL` expression and every rule naming
    `hael/SIMPLE` in `scripts/` move to `hael/SIMPLE-Cryo`, and the checker also fails on a page under `docs/`
    (outside `media/` and `CLAUDE.md`) that the `nav:` does not list, with a planted case shown to fail.
13. **Ledger rule.** A rule that reading can check gets its check: decision 12's nav check, and a check that no page
    under `docs/` and not `README.md` contains `conda` as a word or `v3.0`/`3.0.0` (added to `check_docs_site.py`
    or to `human_docs` through the profile, whichever owns such rules; the run reads both and says which), each with
    a planted violation shown to fail.

## 4. Out of scope

- The GitHub rename, Pages settings, a redirect from the old Pages URL, and pushing: the maintainer's.
- XEMA's and mlx-fortran's texts that name `hael/SIMPLE`; the report lists them with the line to change.
- Fortran code, CMake logic, the build scripts other than `compile_conda.sh`, the CI workflows (a Pixi job in CI is
  proposed in the report, not added), `AGENTS.md`, and the content of the algorithm chapters and tutorials beyond
  URLs, navigation and figure placeholders.
- Producing real images.

## 5. Phases

Each phase ends with `scripts/check_tree.sh` passing, `python3 .github/skills/simple-docs-site/scripts/check_docs_site.py`
passing (from Phase 2 on), and an entry in Progress.

### Phase 0: base and tools

- Record the base commit and launch differences. Install Pixi (`curl -fsSL https://pixi.sh/install.sh | bash`,
  into `~/.pixi`, with `PIXI_NO_PATH_UPDATE=1` so no shell file of the account changes) and record its version.
  A virtual environment in scratch with `mkdocs-material` and `pymdown-extensions` from PyPI (Python 3.12), versions
  recorded. Build the current site with `mkdocs build --strict` into scratch and record its warnings: that is the
  base the later builds are compared with.
- The base's static gate. Re-read section 2's premises on the launched tree and record any difference.
- Exit: Pixi and MkDocs run; the base site builds (or its strict warnings are recorded); the gate's result recorded.

### Phase 1: Pixi

- Write `pixi.toml` (decision 4), `pixi install`, `pixi run build` in a copy of the tree in scratch made with
  `git archive` plus the launch differences plus the new files, configured from scratch (no copied `.deps/`, so the
  OpenBLAS download and build is exercised as a user would see it), then the same in the repository itself. The fast
  gate passes in the Pixi environment. `simple_exec prg=info_machine` and `simple_exec prg=list` run from the
  installed build with the environment the page will tell users to load. The NICE feature: `pixi run` of its build
  and `nice_local` starting and answering on its port, then stopped. The CUDA feature: solved and installed on
  `linux-64` (the build with MLX is not required to run on dell, which has no GPU; record what was checked).
  `pixi lock` succeeds for `osx-arm64` (the macOS build is checked by the maintainer or a Mac session).
- Delete `compile_conda.sh`; update the slurm guide and the onboarding slides (decision 5); `.gitignore`.
- Exit: `pixi run build` from a fresh copy passes its fast gate; the lock file covers both platforms; no Conda
  mention left outside dated records.

### Phase 2: name, development model, release 3

- Decisions 1, 2, 3, 7: README, the URLs in every file of the file table, the development-model text, the installation
  page rewritten (decision 6). The skill's and checker's URL changes and the new checks (decisions 12, 13), each
  shown to fail on a planted case.
- Exit: `rg -n 'hael/SIMPLE([^-]|$)|hael\.github\.io/SIMPLE([^-]|$)'` finds only dated records; no living page calls
  release 3 stable or offers its tarball; the checks pass.

### Phase 3: the site

- Decisions 8, 9, 10, 11: `mkdocs.yml`, `docs/stylesheets/extra.css`, the home page, the quickstart page, landing
  pages and placeholders. `mkdocs build --strict` passes. The built site is looked at: screenshots of the home page,
  the installation page and one algorithm chapter in light and dark (a headless browser on dell if one is available,
  otherwise the run serves the site and records the HTML checks it could do) kept in `scratch/keep/screens/`.
- The report `simple_cryo_site_and_pixi_report.md` beside this plan: what changed by phase with file counts; the
  maintainer's steps in order (rename the repository on GitHub, check that Pages deploys to the new URL, update the
  remote of each checkout with `git remote set-url`, update XEMA's and mlx-fortran's lines, decide on a redirect
  for the old Pages URL); every placeholder with its suggestion; what was verified and what was not (the macOS build
  through Pixi, the CUDA route); decisions taken under delegation; a commit message.
- Exit: the strict build, both checks and the static gate pass; the report is written.

### File table

| File | What | Phases |
| --- | --- | --- |
| `pixi.toml` `pixi.lock` `.gitignore` | Pixi workspace and lock; ignore `.pixi/` | 1 2 3 |
| `compile_conda.sh` | deleted | 1 |
| `docs/guides/slurm.md` | Pixi activation in the batch script | 1 2 3 |
| `docs/media/for_developers/onboarding/SIMPLE_developer_onboarding_slides.md` | Conda line, URLs | 1 2 |
| `README.md` | rewritten | 2 3 |
| `CMakeLists.txt` | `HOMEPAGE_URL` only | 2 |
| `src/utils/runtime/simple_timer.f90` | header comment only | 2 |
| `mkdocs.yml` | name, URLs, theme, nav | 2 3 |
| `docs/` | pages, landing pages, stylesheet, images, new pages | 2 3 |
| `.github/skills/simple-docs-site/SKILL.md` | URL, nav rule | 2 3 |
| `.github/skills/simple-docs-site/scripts/check_docs_site.py` | URL, nav and wording checks | 2 3 |
| `scripts/house/` `scripts/simple_check.py` | only if decision 13's wording check belongs there | 2 |
| `AI_notes/notes/planned/nightly_suite_triage.md` | URL | 2 |
| `AI_notes/notes/planned/simple_cryo_site_and_pixi.md` `AI_notes/notes/planned/simple_cryo_site_and_pixi_report.md` | Progress, report | 0 1 2 3 |
| `AI_notes/notes/README.md` | the row of this note | 3 |

## 6. Rules and stops

- No commit, no push, no move of HEAD; changes stay in the working tree. The maintainer's checkout `~/src/SIMPLE`
  on dell and its build are read only. No GitHub call that changes anything.
- Network use is limited to the Pixi installer, conda-forge, PyPI (MkDocs), and the downloads SIMPLE's build makes.
- Pages for people follow `scripts/house/documentation_policy.md`: a named reader, explanation before detail, no
  dates, status, plans or record paths. Write the new text; do not copy specter's.
- A Pixi failure does not stop the run: if Pixi cannot be installed, cannot solve `linux-64` with a GNU Fortran 15
  toolchain and decision 4's dependencies after the obvious alternatives were tried, or its build fails the fast
  gate for a reason only a change of SIMPLE's CMake logic would fix, the run records what it tried and the error,
  keeps `pixi.toml` as far as it got, writes the installation page for it with the gap named in the report, and goes
  on with Phases 2 and 3, which do not depend on it.
- Stop only if `mkdocs-material` cannot be installed or the static gate fails on the base. Everything else is
  decided, recorded in Progress, and the run goes on.

## Progress

(written by the run, one entry a phase)
