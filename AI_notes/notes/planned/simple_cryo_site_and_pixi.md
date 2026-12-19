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
    site-look answer; ruling R4, applied here for the first time in Phase 2: the skill is edited for the URL and the
    `nav:` rule only, other changes to it are proposals in the report): the site's URL, `mkdocs.yml` now has a `nav:`
    and a new page gets a line in it as well as on its landing page, the link rule's base URL. `check_docs_site.py`'s
    `URL` expression and every rule naming `hael/SIMPLE` in `scripts/` move to `hael/SIMPLE-Cryo`, and the checker
    also fails on a page under `docs/` (outside `media/` and `CLAUDE.md`) that the `nav:` does not list, with a planted
    case shown to fail.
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

- Record the base commit and launch differences (ruling R1: nothing is pinned; the base is the launched copy's HEAD
  with its launch differences, and master is not followed during the run). Install Pixi
  (`curl -fsSL https://pixi.sh/install.sh | PIXI_NO_PATH_UPDATE=1 bash`, into `~/.pixi`, so no shell file of the
  account changes) and record its version (ruling R2: Pixi stays installed after the run, and the report says where).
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
| `scripts/house_profile.py` | `HUMAN_LABELS`, decision 13's labels for `human_docs` (row added in Phase 2, ruling R3) | 2 |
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

### Phase 0, 2026-12-18 (dell): base and tools. Done.

Files changed: this plan only (rulings R1 and R2 written into Phase 0's first item; this entry). Evidence is under
`~/agent_runs/simple_cryo_site/scratch/logs/` (`<logs>` below); the session's journal is
`~/agent_runs/simple_cryo_site/state/journal_phase_0.md`.

- Base (ruling R1, applied here for the first time): HEAD `c1d0e2a6e` on `master`, one commit ahead of
  `origin/master`. One launch difference, the maintainer's own: `AI_notes/notes/planned/gpu_master_flow.md` modified
  (28 lines in, 24 out), which this run does not touch.
- Pixi (ruling R2, applied here for the first time): 0.87.0 at `~/.pixi/bin/pixi`, installed with the official
  installer and `PIXI_NO_PATH_UPDATE=1` (`<logs>/pixi_install.log`); `~/.bashrc` and `~/.bash_profile` unchanged.
  The installer sends one anonymous installation ping to prefix.dev; the run sets `PIXI_NO_TELEMETRY=1` and
  `DO_NOT_TRACK=1` for its own Pixi commands. `pixi info` sees `linux-64`, glibc 2.28 (`<logs>/pixi_info.log`); its
  default package cache is under `/home`, so the run points `PIXI_CACHE_DIR` at its scratch. conda-forge answers
  through Pixi: `gfortran` 15.2.0, 15.3.0, 16.1.0 and 16.2.0 exist for `linux-64` (`<logs>/pixi_search_probe.log`).
- MkDocs: a Python 3.12 virtual environment in `scratch/keep/mkdocs_venv` with mkdocs 1.6.1, mkdocs-material 9.8.3,
  pymdown-extensions 14.0 (Markdown 3.11.4, Pygments 2.21.0) from PyPI (`<logs>/mkdocs_pip_install_keep.log`).
- The base site: `mkdocs build --strict` fails with three warnings, all in `docs/guides/train_cavg_cnn.md`, whose
  links `../../scripts/sscnn/CNN.md` (twice, once with `#same-object`) and `../../scripts/sscnn/README.md` leave
  `docs/` (`<logs>/mkdocs_base_strict.log`). The targets exist in the tree, so `human_docs` passes them, but they
  break on the site; Phase 2 or 3 turns them into GitHub URLs, as the skill's rule asks, so that Phase 3's strict
  build can pass. Without `--strict` the base builds 56 pages (`<logs>/mkdocs_base_nonstrict.log`). Material 9.8.3
  prints a notice that it reaches end of life on 2027-05-05 with Zensical as its successor (silenced by
  `NO_MKDOCS_2_WARNING=1`); the report's Zensical follow-up (decision 11) should cite it.
- Gates on the base: `scripts/check_tree.sh` passes, 20 checks, 1064 findings in the ledger, on Python 3.12
  (`<logs>/check_tree_base.log`); `check_docs_site.py` reports 0 problems on Python 3.6 and 3.12.
- Section 2 re-read on the launched tree: its statements hold, with these differences. (1) The old URLs are on eight
  pages under `docs/`, not nine: `algorithms/single/atomic_density_model.md`, `algorithms/single/atomicity_prior.md`,
  `guides/git.md` (the SSH form `git@github.com:hael/SIMPLE.git`), `guides/set_up_claude_code.md`, `index.md`,
  `installation.md`, `tutorials/betagal/index.md`, `tutorials/index.md`. (2) No rule in `scripts/` names
  `hael/SIMPLE`; decision 12's URL change is the checker's expression alone. (3) The planned note
  `AI_notes/notes/planned/optional_gtk_build.md` names `compile_conda.sh` (its lines 186 and 237), a Conda mention
  section 2 did not list; Phase 1, which deletes the script, decides on it. (4) No page under `docs/` outside
  `media/` (release notes and tutorials included) contains `v3.0`, `3.0.0` or the word `conda` except
  `guides/slurm.md` line 52, so decision 13's check needs no exception there. The specter premises are not on the
  tree; Phase 3 reads the site.
- Exit: Pixi runs (`pixi --version`, `pixi info`, `pixi search`); MkDocs runs and the base site's strict warnings
  are recorded above; the gate's result is recorded above.

### Phase 1, 2026-12-18 (dell): Pixi. Done.

Files changed: `pixi.toml` and `pixi.lock` (new), `.gitignore` (`/.pixi/`), `compile_conda.sh` (deleted with `rm`),
`docs/guides/slurm.md` (the batch script's activation line), the onboarding slides (the `compile_conda.sh` line), and
this plan (this entry). No file outside the file table. Evidence is under `~/agent_runs/simple_cryo_site/scratch/logs/`
(`<logs>`), the scripts that made it in `scratch/keep/tools/`; the journal is `state/journal_phase_1.md`.

Details set by the run (decision 4 leaves them open), with the reason:

- Packages, all from conda-forge: `gcc`, `gxx`, `gfortran` 15.* (15.3.0 solves on every platform; these packages give
  the plain `gcc`, `g++`, `gfortran`, also on `osx-arm64`, checked in the packages' file lists), `cmake` >=3.25
  (4.5.1), `make`, `perl`, `git`, `pkg-config`, `fftw` (build `nompi*`; it ships `libfftw3f_threads`), `libtiff`,
  `libjpeg-turbo`, `zlib`, `libcurl`, `gtk3`, `python` 3.12.*. Four more, each for a failure seen: `glib` (GTK 3's
  pkg-config flags name `lib/glib-2.0/include`, which `libglib` alone lacks: the first configure stopped there),
  `liblzma-devel` and `jbig` (otherwise CMake linked `/usr/lib64/liblzma.so` and `/usr/lib64/libjbig.so` from the
  system), and on Linux `binutils` (conda-forge's compilers bring `ar`, `ld`, `nm` and `ranlib` only under prefixed
  names, so CMake took `/usr/bin/ar` and its siblings). With these, a fresh build's `CMakeCache.txt` names nothing
  outside the environment but glibc's own libraries.
- No `TIFF_INCLUDE_DIR` or `TIFF_LIBRARY_RELEASE` (which `compile_conda.sh` passed): `-DCMAKE_PREFIX_PATH=$CONDA_PREFIX`
  suffices. No `LD_LIBRARY_PATH`: CMake's install RPATH already holds `.pixi/envs/default/lib`, and `ldd` of the
  installed `simple_exec` resolves every library but glibc's there (`libgomp`, `libstdc++`, FFTW, TIFF, curl). The
  build is therefore tied to the checkout's `.pixi/` folder.
- Platforms `linux-64` and `osx-arm64`, plus `osx-64` and `linux-aarch64`, which solved with the manifest unchanged
  (`<logs>/pixi_lock_four_platforms.log`). Only `linux-64` is built; the other three are solved, not built.
  `requires-pixi = ">=0.87"`: Pixi 0.87.0 writes lock format 7. The Linux packages need glibc 2.28 or newer
  (`sysroot_linux-64` 2.28).
- Tasks: `configure` (Release, tests, `FORTLS=OFF`, `NICE=OFF`, `-G "Unix Makefiles"`, the environment's compilers,
  `CMAKE_PREFIX_PATH` and Python named explicitly so that `AutoDetectGCC.cmake` cannot pick a Homebrew `gfortran-16`
  on a Mac), `compile` (on `scripts/simple_build_jobs.sh`'s job count), `gate` (`scripts/run_fast_gate.sh build`),
  `install` (only after the gate, as in `compile_clean.sh`) and `build`, which runs the four in order. The make step is
  named `compile` because decision 4's one command is `pixi run build` and two tasks cannot share the name.
- NICE: a feature `nice` in the default environment with the tasks `configure-nice` (`-DNICE=ON`) and `build-nice`; a
  separate environment would have its own compilers' path and reconfigure `build/` from scratch. `FORTLS` stays off:
  it installs an editor plug-in, a developer's choice.
- No activation. Pixi can source `build/add2.bashrc` as an activation script, but it then warns on every command that
  the file lacks a `.sh` or `.bash` extension (and before the first build that it is missing), and the file's name is
  CMake's. Decision 4's fallback applies: the page says to source `build/add2.bashrc`, which is all the installed
  programs need (checked in a shell started with `env -i`).
- CUDA: a feature `cuda` on `linux-64` in an environment `cuda` (with `nice`): `cuda-version` 13.0.*, `cuda-nvcc`,
  `cuda-libraries-dev`, `cudnn` 9.*. CUDA 13.0 because `scripts/mlx_cuda_preflight.py` accepts 12.8 and 12.9 only with
  GCC 14 or older and 13.0 with GCC 15; conda-forge's newest is 13.5, outside it. The components are what MLX's CUDA
  backend links (cuBLASLt, cuFFT, cuSOLVER, NVRTC, the runtime, the driver stub, cuDNN) and nvcc: 2.0 GB to download,
  where the `cuda-toolkit` metapackage is 2.6 GB with the Nsight tools and pulls CMake back to 4.2.3. No CUDA system
  requirement: Pixi 0.87 deprecates the `[system-requirements]` table (a warning on every command), its replacement
  solves the default environment once more for an extra named platform, and the feature solves without either;
  SIMPLE's preflight checks the driver when it configures.
- macOS's GPU route keeps Homebrew's `mlx` and `mlx-c`: conda-forge has `mlx` for `osx-arm64` but no `mlx-c`, and
  `cmake/MLXF.cmake` takes Homebrew's.
- `AI_notes/notes/planned/optional_gtk_build.md` keeps its two `compile_conda.sh` lines (Phase 0, difference 3): they
  are that plan's file table and Progress for its work of 2026-11-30, a record of what it changed. They are not
  rewritten, and the report lists them.

Evidence:

- Fresh copy (`git archive` of HEAD plus every changed and new file of the working tree; no `.git`, `.deps` or `.pixi`;
  an empty package cache; a shell started with `env -i`, so neither the login compilers nor the maintainer's SIMPLE was
  on `PATH`): `pixi install` 3.3 s wall for 134 packages, 345 MB (`<logs>/fresh_pixi_install.log`); then
  `pixi run build` 3 min 05 s wall at load about 6, peak memory 0.75 GB, OpenBLAS and gtk-fortran downloaded and
  built, the static gate passed and the fast suites passed 15 of 15, then installed (`<logs>/fresh_pixi_run_build.log`).
  With only `source build/add2.bashrc`, `simple_exec prg=info_machine` and `prg=list` exit 0
  (`<logs>/fresh_installed_check.log`).
- The repository: `pixi run build` passed (`<logs>/repo_pixi_build_v2.log`, before `binutils`). The rebuild with the
  final manifest compiled and its fast gate failed 14 of 15 (`<logs>/repo_pixi_build_v3.log`): `unit_parallel`'s
  `test_local_parts_run`, "no more parts ran at once than computing units" and "and the units were used together".
  The kept fixture shows a race in the test, not in the scheduler: the stand-in part script of
  `src/utils/qsys/simple_qsys_ctrl_tester.f90` touches its `JOB_FINISHED` sentinel before it appends its `end` time,
  the scheduler starts the next part on the sentinel, and part 1's end time was written 4 ms after part 4 started, so
  three parts appear to overlap where two ran. Fortran code is outside this plan (section 4), section 6 does not stop
  on it, and the report proposes the fix (the end time before the sentinel). The rerun passed and installed
  (`<logs>/repo_pixi_build_v3b.log`); `unit_parallel` passed 20 of 20 alone and 60 of 60 at twelve at once, and the fast
  suites 5 of 5 (`<logs>/race_unit_parallel_*.log`, `<logs>/repeat_gate_repo.log`): one failure in nine gate runs.
  The final build's programs run as above (`<logs>/repo_installed_check_final.log`).
- NICE: `pixi run build-nice` passed (`<logs>/repo_pixi_build_nice.log`; NICE's packages from PyPI, Tailwind CSS from
  GitHub). `nice_local`, started with `HOME` in the run's scratch (on dell `~/.nice/nice_4_0` is the maintainer's and
  was not touched), answered on port 8000 after 4 s with a redirect to its login page, "SIMPLE Login", HTTP 200
  (`<logs>/nice_local_check.log`), and was stopped by PID.
- CUDA, on a machine without a GPU (`<logs>/repo_pixi_install_cuda.log`, `<logs>/cuda_env_check.log`): the environment
  installs in 15 s; nvcc 13.0.88 compiles and links a kernel for `sm_90` and `sm_120` with the environment's g++ 15.3.0
  as host; every library MLX links is in `$CONDA_PREFIX/lib`; the preflight finds the toolkit through the nvcc on
  `PATH`, accepts CUDA 13.0, finds its runtime, cuDNN 9 and g++ 15.3.0, and says that no NVIDIA device is visible.
  Not verified: a CUDA build of MLX and SIMPLE. Two things to watch on a GPU host: conda-forge puts the CUDA headers in
  `$CONDA_PREFIX/targets/x86_64-linux/include`, while mlx-fortran links `<toolkit>/include` for MLX's run-time
  compiler, the toolkit being the parent of the run-path folder that holds `libnvrtc`; and `cuda-nvcc` brings the
  conda compilers' activation (`CFLAGS`, `LDFLAGS`, `NVCC_PREPEND_FLAGS`), which a first configure takes in.
- Seen and not from this change, for the report: CMake 4.5's author warning CMP0225 on the gtk-fortran
  `ExternalProject_Add` (`cmake/Dependencies.cmake`); binutils 2.46's "requires executable stack" for three objects
  (`json_value_module`, `simple_stream_stage_pool2D`, `simple_commanders_cavgs`); gfortran's unused
  `has_search_input` in `simple_strategy3D_inplane_tester.f90`; Pixi skips gtk3's and gdk-pixbuf's post-link scripts
  by default (`run-post-link-scripts`), which matters, if at all, to `simple_viewer`'s image loaders.
- For Phase 2: the installation page needs glibc 2.28, keeping `.pixi/`, `source build/add2.bashrc`, `pixi run
  build-nice`, `pixi run -e cuda build` on a GPU host, and that Pixi needs no Conda; the "conda" word check of
  decision 13 must accept `conda-forge`, the channel's name.

Exit: `pixi run build` from a fresh copy passes its fast gate (above); `pixi.lock` covers `linux-64` and `osx-arm64`
(and `osx-64`, `linux-aarch64`); no Conda mention is left outside the record: `git grep -iw conda` finds `conda-forge`
on the slides and in `pixi.toml`, this plan, and `optional_gtk_build.md`'s record of its own work.

### Phase 2, 2026-12-18 (dell): the name, the development model and release 3. Done.

Files changed (21): `README.md`; `docs/installation.md`, `docs/index.md`, `docs/guides/index.md`,
`docs/guides/development_model.md` (new), `docs/guides/git.md`, `docs/guides/set_up_claude_code.md`,
`docs/guides/train_cavg_cnn.md`, `docs/algorithms/single/atomic_density_model.md`,
`docs/algorithms/single/atomicity_prior.md`, `docs/tutorials/index.md`, `docs/tutorials/betagal/index.md`, the
onboarding slides; `mkdocs.yml`, `CMakeLists.txt`, `src/utils/runtime/simple_timer.f90`; the skill
`simple-docs-site` and its `check_docs_site.py`; `scripts/house_profile.py`;
`AI_notes/notes/planned/nightly_suite_triage.md`; this plan. Evidence is under
`~/agent_runs/simple_cryo_site/scratch/logs/` (`<logs>`); the journal is `state/journal_phase_2.md`.

Rulings applied for the first time: R3, the file-table row for `scripts/house_profile.py` (decision 13's labels live
there, see below); R4, the skill edited for its URL only in this phase (written into decision 12).

Details set by the run, with the reason:

- The name (decision 1): `site_name: SIMPLE-Cryo`, `site_url`, `repo_url`, `repo_name`, the README's heading, the home
  page's heading, `HOMEPAGE_URL`, every GitHub and Pages URL, the SSH form in the Git guide, and `cd SIMPLE-Cryo` after
  each clone. `set_up_claude_code.md` names the checkout as `~/src/SIMPLE` twice more (a `SIMPLE_PATH` line and
  `cd ~/src/SIMPLE && claude`); both follow the clone's folder and now say `SIMPLE-Cryo`. The header of
  `simple_timer.f90` keeps its 80 columns without `v3.0` (the formatter's check passes).
- The development model (decision 2) is a page, `docs/guides/development_model.md`, rather than a section of the
  installation page: four places link it (the README, the home page, the installation page, the guides' landing page),
  and Phase 3's *Get started* tab can list it. It says only what the workflows do (static gate on every push and
  pull request; a Linux Release build with the fast gate on a push to `master` that changes code; nightly the debug,
  NICE and coarray builds and the library and high-level tests on Linux and macOS) and that a release branch will be
  offered later, with no date. The README carries three sentences and the link.
- The README (decision 7): heading, one sentence, the build and test badges, what it does, Install (the Pixi commands
  and the guide's link), the development model, the real-data badges, the Zenodo unit tests, documentation, who
  develops and supports it, licence. The ASCII banner is removed rather than kept without its version: it spells
  SIMPLE above a heading that says SIMPLE-Cryo. The shields (licence, platform, CMake, compiler, FFTW, version) go;
  the licence has its section.
- Release 3 (decision 3): the README's banner version, badge, "Release" section and tarball route, the installation
  page's GitHub Releases pointer, the home page's "Releases" line (replaced by the development model's line) and
  `v3.0` in the timer header are gone. The release notes and the Zenodo tests stay.
- The installation page (decision 6), rewritten as one text: Pixi first (requirements in Linux and macOS tabs,
  install Pixi, clone, `pixi run build`, `source build/add2.bashrc`, check, a warning to keep `.pixi/`, update,
  options, where Pixi keeps its files), then the build without Pixi (the requirements table, the dependencies in Linux
  and macOS tabs, the standard build, the environment, checking, updating, custom prefix and compilers, FFTW from
  source), then what both routes share (build options, GTK-less, the GPU route, NICE in tabs "With Pixi" and "Without
  Pixi", caches and offline builds). Options reach Pixi as `pixi run configure -D<option>`: Pixi appends extra
  arguments to a task's command, but drops them on `pixi run build`, whose command is empty (checked on a probe
  workspace). On Apple silicon the default build needs Homebrew's `mlx` and `mlx-c` with Pixi too, since
  `cmake/MLXF.cmake` takes them from Homebrew; the page says so in the requirements. The optional Conda sentence of
  decision 5 is not written: decision 13's check would report it. `mkdocs.yml` gains `pymdownx.tabbed` (alternate
  style) for the tabs.
- A reviewer with no part in the writing compared the old and the new page for lost facts: none lost, three
  corrected (the `BUILD_TESTS=OFF` build must skip the gate step itself, because `run_fast_gate.sh` exits 2 without
  tests; the page-wide "run the commands from the root of the checkout"; the Apple-silicon requirement above). Its
  fourth point, the old page's "commands can differ for older releases", leaves with the Releases pointer.
- `docs/guides/train_cavg_cnn.md`'s three links out of `docs/` (Phase 0's strict warnings) are GitHub URLs now.
- Decision 13's checks. `human_docs` owns the labels a page for people must not carry, takes a repository's own from
  the profile's `HUMAN_LABELS`, and runs in the static gate on every push; `check_docs_site.py` runs only by hand.
  But `human_docs` reads `docs/` alone, and widening a house check would change XEMA's and mlx-fortran's gates. So the
  labels are written once, in `scripts/house_profile.py`: `release3` (`v3.0`, `3.0.0`, `v3b<n>`), `conda` (conda,
  anaconda, miniconda, mamba, micromamba as words; `conda-forge` passes) and `old-name` (`hael/SIMPLE` or
  `hael.github.io/SIMPLE` not followed by `-Cryo`). `human_docs` applies them to `docs/`, and `check_docs_site.py`
  applies the same labels to `README.md` (with its link-target check). `old-name` goes beyond decision 13's two, under
  the house rule that a rule reading can check gets its check (decision 1); `v3b<n>` covers the old banner.
- Decision 12's checker changes: the URL expression is `hael/SIMPLE-Cryo`; the `nav:` check reports a page under
  `docs/` (outside `media/` and `CLAUDE.md`) that the `nav:` leaves out and a page it names that `docs/` lacks, and is
  skipped while `mkdocs.yml` has no `nav:` (Phase 3 adds one). No rule in `scripts/` named `hael/SIMPLE` (Phase 0).

Evidence:

- Before the edits: the phase notes' search (`rg -n -i` of
  `'\bconda\b|anaconda|mamba|3\.0\.0|v3\.0|v3b1|releases/tag'` over `README.md`, `docs`, `mkdocs.yml`, `.github`,
  `CMakeLists.txt` and `simple_timer.f90`) found the README's `v3b1` (line 3), badge `3.0.0` (12), stable release and
  `releases/tag` (67, 69) and tarball (114 to 116), the timer's `SIMPLE v3.0`, and `conda-forge` on the slides
  (`<logs>/phase2_rg_release_conda_before.log`). The exit's URL search found 46 lines in 16 files
  (`<logs>/phase2_rg_urls_before.log`); `rg` skips hidden folders, so the same search with `--hidden` adds the
  skill's three lines and the checker's expression (`<logs>/phase2_rg_urls_before_hidden.log`).
- The checks shown to fail: on the unchanged pages `human_docs` reported 19 `old-name` lines on eight pages
  (`<logs>/human_docs_labels_before_fix.log`) and `check_docs_site.py` 11 lines of the README, 12 with `v3b<n>`
  (`<logs>/check_docs_site_readme_before_fix.log`); a planted page `docs/guides/zz_label_plant.md` was reported for
  `conda` and `release3` and not for its `conda-forge` line, then removed (`<logs>/plant_human_docs_labels.log`); in a
  scratch copy, a `nav:` without `guides/slurm.md` and with a missing page gave 2 problems, a complete `nav:` 0, a
  link to a missing file under the new URL 1, a README with release 3, Conda, the old name and a missing link target 4
  (`<logs>/plant_check_docs_site.log`, script `scratch/keep/tools/plant_check_docs_site.sh`); 20 label cases, 0 wrong.
- After the edits: the release search finds only `conda-forge`, the channel's name (`docs/installation.md` five
  times, the slides once; `<logs>/phase2_rg_release_conda_after*.log`). Release 3 is otherwise named only by the
  historical release notes (`docs/release_notes/2.1_release_note.txt`: "SIMPLE 3.0 is planned"), which stay. The URL
  search, with or without `--hidden`, finds this plan, which describes the rename, and
  `AI_notes/notes/completed/phase5_workflow_gates_and_nightly_runner_handover.md`, a dated record
  (`<logs>/phase2_rg_urls_after*.log`).
- `scripts/check_tree.sh` passes, 20 checks, 1064 findings in the ledger (`<logs>/check_tree_phase2_end.log`);
  `check_docs_site.py` 0 problems on Python 3.6 (`<logs>/check_docs_site_phase2_end.log`); `mkdocs build --strict -d
  scratch/site` passes with no warning, 57 pages (`<logs>/mkdocs_strict_phase2_end.log`; the base had three
  warnings). The installation page's anchors, its four tab sets and its two admonitions are in the built HTML.
- An incremental `pixi run build` after the `CMakeLists.txt` and `simple_timer.f90` changes: gate 15 of 15, installed
  (`<logs>/repo_pixi_build_phase2.log`).
- For the report: the lines in XEMA and mlx-fortran that name `hael/SIMPLE` are listed in
  `scratch/keep/xema_mlxf_old_name_lines.txt` (XEMA's README line 64; mlx-fortran's README lines 103 and 226 and three
  lines of its 0.1.0 release texts).

Exit: the URL search finds only the plan and a dated record; no living page calls release 3 stable or offers its
tarball; `check_tree.sh`, `check_docs_site.py` and the strict build pass.

### Phase 3, 2026-12-18 (dell): the site and the report. Done.

Files changed (12): `mkdocs.yml`, `docs/stylesheets/extra.css`, `docs/index.md`, `docs/guides/quickstart.md` (new),
`docs/guides/index.md`, `docs/installation.md`, `docs/tutorials/index.md`, `docs/assets/images/SIMPLE_logo_on_dark.png`
(new), the skill `simple-docs-site`, `AI_notes/notes/README.md`, this plan, and the report
`simple_cryo_site_and_pixi_report.md` (new). No file outside the file table. Evidence is under
`~/agent_runs/simple_cryo_site/scratch/logs/` (`<logs>`), the scripts in `scratch/keep/tools/`, the screenshots in
`scratch/keep/screens/`; the journal is `state/journal_phase_3.md`. Specter's form was read in the checkout
`~/src/specter` on dell (its `mkdocs.yml` and `docs/index.md`); no text of it is used.

Details set by the run, with the reason:

- The tabs (decision 8): six, Home, Get started (installation, quickstart, development model, tutorials), User guide
  (the users' guides, landing `guides/index.md`), Algorithms (the landing page's reading order, the heterogeneity and
  SINGLE sections as sub-sections, the four chapters it names outside its numbered list after the numbered ones),
  Reference (the six commands and the release notes) and Develop (the five developers' guides), following the split of
  `guides/index.md`. Six and not five: the labels are short and fit the bar of a 1,400-pixel window (screenshots).
  `validation: nav: omitted_files: warn` makes the strict build fail on a page the `nav:` leaves out.
- The quickstart is `docs/guides/quickstart.md`: it checks that SIMPLE runs, says where the data come from, and walks
  through the tutorial's sections 1 to 6 to the first class averages with a sentence on what each produces and links
  to their anchors, without copying the tutorial's commands; then where to go next.
- The palette (decision 9; `scratch/keep/tools/palette_contrast.py`, `<logs>/palette_contrast.log`): the logo's blue
  `#2298c9`, orange `#da831a` and yellow `#dcd22d`, measured as the median of its saturated pixels. The logo's own blue
  and orange read at 3.3 and 2.9 to 1 on white, so the light scheme takes them darker, same hue: primary `#1b779d`
  (5.0 to 1 on white, and white header text on it 5.0 to 1), accent `#aa6614` (4.6 to 1). On Material's slate
  (`#1e2129`) links are `#229acb` (5.0 to 1) and the accent is the logo's orange itself (5.5 to 1). Yellow marks
  highlighted text only. The header is the primary blue in both schemes. Default fonts.
- The logo: `SIMPLE_logo_on_dark.png` was made on dell from the existing PNG by `scratch/keep/tools/logo_on_dark.py`
  (Pillow): the grey pixels (white, the black lines and their mixtures) become a light grey whose opacity is their
  darkness, the coloured nodes stay. It is the header logo (on the blue header) and the home page's logo in the dark
  scheme; the light scheme shows the original. The stylesheet's rule that hid the site name is gone, so the header
  reads SIMPLE-Cryo beside the logo (decision 1).
- The home page follows specter's order with SIMPLE's own text: the logo, a one-line tagline, the hero, "Why
  SIMPLE?" (maps without a reference, processing during collection, states and flexibility, nanoparticles), "Get
  started" (installation, quickstart, tutorial, development model), "Go further" (guides, algorithms, reference,
  develop), how SIMPLE is developed (two sentences and the link), getting help, licence (with the Zenodo unit tests and
  the release notes) and the three references the old page cited, given by what they describe and their DOI: their
  titles and authors are nowhere in the tree and are not invented. "Getting help" names the repository on GitHub,
  not an issue tracker, which the run could not confirm is open.
- Five placeholders (decision 10), each a `figure-placeholder` with a hatched dashed box of a set width and shape and
  a caption that begins "Suggested image:": the home page's hero and one in "Why SIMPLE?", one each on the
  installation, quickstart and tutorials landing pages. The report lists them with the files that could fill them.
- MkDocs Material stays (decision 11); the extensions added (`pymdownx.blocks.caption`, `pymdownx.details`,
  `pymdownx.emoji` with Material's icons) come with `mkdocs-material` and `pymdown-extensions`, so the deploy workflow
  is unchanged.
- The skill (ruling R4): the paragraph that said `mkdocs.yml` has no `nav:` states the `nav:` rule, and the checker's
  list names the `nav:` check. A line for the README labels of decision 13 would go beyond R4 and is proposed in the
  report.

Evidence:

- `mkdocs build --strict -d scratch/site` passes without a warning, 58 pages (`<logs>/mkdocs_strict_phase3_b.log`).
- The `nav:` rule shown to fail: a page `docs/guides/zz_nav_plant.md` outside the `nav:` stops the strict build ("The
  following pages exist in the docs directory, but are not included in the nav configuration", exit 1) and
  `check_docs_site.py` (1 problem); removed, both pass (`<logs>/plant_nav_real_tree.log`).
- The built HTML checked by `scratch/keep/tools/html_checks.py` (`<logs>/html_checks_a.log`): the six tabs, three card
  grids of four cards with arrow links, the logo in its two variants, the two palettes keyed by `prefers-color-scheme`
  and the toggle, the header logo, the title SIMPLE-Cryo, the palette's values in the served stylesheet, the five
  placeholders with their captions, the installation page's four tab sets, two admonitions and copy buttons. Every
  tutorial anchor the quickstart links exists.
- Screenshots in headless Google Chrome on dell, light and dark, of the home page, the installation page, an algorithm
  chapter (`solve3d`) and the quickstart (`scratch/keep/screens/`, `scratch/keep/tools/screens.sh`). Chrome ran with
  a throwaway profile in scratch and every outside host unreachable, so no download happened: the web font falls back
  to the system's, and MathJax does not load, so the chapter shows its TeX source where the site shows equations.
  The first look found the placeholders' icon at text size; it was set to 2.4 rem.
- `scripts/check_tree.sh` passes (20 checks, 1064 findings in the ledger; `<logs>/check_tree_phase3_a.log`);
  `check_docs_site.py` reports 0 problems. The final runs of the three checks are named in the report.

Exit: the strict build, both checks and the static gate pass; the report is written.

### Maintainer's review on the Mac (2026-12-18)

- The header shows the site name without the wordmark, which is unreadable at that height.
- Hans: "We need a white background for SIMPLE, always had a white background." Decision 9's second palette is
  dropped: one light scheme on white, no toggle, no dark logo on the home page.
- Hans: the preprint SSRN 6234381 "was never published" and "cannot be a hyperlink anywhere". Its link and its
  reference entry are removed from the home page, and the label `unpublished` in `scripts/house_profile.py` keeps
  it off the pages and the README.
- Hans: the browser tab's icon is "our SIMPLE S from the GUI": the favicon is a copy of NICE's `square_logo.png`.
- Hans: the home page cites the SINGLE paper of Science Advances 2021 (doi:10.1126/sciadv.abe6679), in the
  references and from the nanoparticle card.
- Hans: no page mentions coarrays ("will most likely go away"): three mentions removed, label `coarray` added.

### Separate build folders (2026-12-19)

Commit `1aba016f2` moved Pixi to `build-pixi/` so a cached `USE_MLX=OFF` from `build/` cannot hide a GPU build
failure. Both routes still reuse compatible dependencies in `.deps/`. The README, installation guide and quickstart
now use `source build-pixi/add2.bashrc` for Pixi. Removed `scripts/pixi_configure.sh`, which targeted `build/` and
disabled MLX without a Pixi-provided nvcc. The `build` and `build-nice` task graphs both configure directly
through `pixi.toml`, leaving CUDA selection to the existing preflight.
