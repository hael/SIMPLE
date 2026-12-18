---
name: simple-docs-site
description: Use when writing, moving or editing SIMPLE's published documentation under docs/ (the MkDocs site at hael.github.io/SIMPLE-Cryo - algorithm chapters, guides, command reference, tutorials, release notes, installation), when a code change renames or removes something a docs/ page names, when linking between docs/ and AI_notes/, src/ or a skill, or when merging upstream edits made at the old paths under doc/ (moved to docs/ on 2026-12-03 and to AI_notes/ on 2026-12-17).
---

# `docs/`: the published documentation site

`docs/` holds the pages for people: users, reviewers and contributors. MkDocs Material builds it
(`mkdocs.yml`, `docs_dir: docs`) and `.github/workflows/docs_build_and_deploy.yml` deploys it to
https://hael.github.io/SIMPLE-Cryo/ on every push to `master` that touches `docs/**` or `mkdocs.yml`. The record
of the agents and the maintainer (policies, notes, the register, the generated code map, guides for agents) is
`AI_notes/` and is not published. `scripts/house/documentation_policy.md`, shared with XEMA and mlx-fortran,
says which reader each area serves and how a page for people is written; `docs/CLAUDE.md` imports it and this
skill.

## Where a page goes

| Content | Location (landing page) |
| --- | --- |
| Algorithm chapters: estimators, models, rationale | `docs/algorithms/` (`README.md`); heterogeneity in `heterogeneity_analysis/` |
| Task-oriented guides: using SIMPLE, and developing it (debugging, git, cluster setup, Claude Code) | `docs/guides/` (`index.md`) |
| One page per command: inputs, options, outputs, limitations | `docs/reference/` (`index.md`) |
| Dataset walk-throughs | `docs/tutorials/<dataset>/index.md`, images in `images/` |
| Release notes, installation, home page | `docs/release_notes/`, `docs/installation.md`, `docs/index.md` |
| Logo, CSS, MathJax setup | `docs/assets/images/`, `docs/stylesheets/extra.css`, `docs/javascripts/mathjax.js` |
| Sources of figures and slides, Word guides, the 2017 LaTeX tutorials | `docs/media/` (not published: `exclude_docs`) |

Moved on 2026-12-03: `doc/algorithms/**` to `docs/algorithms/**`; `doc/user_guide/user_guide.md` to
`docs/guides/project_workflows.md`; `doc/user_guide/simulated_workflows.md` and
`doc/relocating_project_data.md` to `docs/guides/`; the six command pages of `doc/user_guide/`
(`reconstruct3D_wave`, `reproject`, `simulate_movie`, `simulate_particles`, `simulate_scattering`,
`update_project`) to `docs/reference/`; `doc/release_notes/` to `docs/release_notes/`; `doc/index.md` and
`doc/installation.md` rewritten as `docs/index.md` and `docs/installation.md`. Moved on 2026-12-17: the how-tos a
person follows from `doc/how2s/` to `docs/guides/` (without the `how2` prefix), the developer media to
`docs/media/`, and the rest of `doc/` to `AI_notes/`. There is no `doc/` any more (check `doc_layout`).

`mkdocs.yml` has a `nav:`, the site's six tabs: Home, Get started (installation, quickstart, the development
model, tutorials), User guide (the users' guides of `docs/guides/`), Algorithms, Reference (commands, release
notes) and Develop (the developers' guides). A section's landing page is its `index.md` (`README.md` in
`algorithms/`), named first in the section without a title; `use_directory_urls: false` serves `page.md` as
`page.html`. A new page gets a line in the `nav:` and, with one line, on its section's landing page
(`docs/algorithms/README.md` keeps reading order). A page the `nav:` leaves out fails `mkdocs build --strict`
(`validation: nav: omitted_files: warn`) and `check_docs_site.py`.

## Rules

Silent ones first.

- Every `.md` under `docs/` is published, except `docs/CLAUDE.md` and `docs/media/` (`exclude_docs` in
  `mkdocs.yml`). Never put an `AGENTS.md`, plan, scratch note or other agent file there; plans go to
  `AI_notes/notes/planned/` (`AI_notes/guides/how2write_agent_plans.md`).
- A page carries none of the record's labels: no dates (release notes aside), section signs, verification
  banners, `TODO`, or paths and names of the record (`AI_notes/...`, `notes/completed`). Where a page needs the
  record, one sentence says that the maintainers' record is in the `AI_notes` folder. A decision log, a measurement
  campaign or a ruling goes into the note; the page states the result and its reason. `human_docs` enforces it.
- A link from `docs/` to anything outside it (`src/`, `scripts/`, `LICENSE`, `cmake/`) is an absolute URL:
  `https://github.com/hael/SIMPLE-Cryo/blob/master/<path>` for a file, `.../tree/master/<path>` for a folder.
  A relative link out of `docs/` breaks on the site. Nothing checks an absolute URL, and files are renamed
  (`simple_rec3D_pcg_strategy.f90` became `simple_rec3D_exec.f90`), so run `scripts/check_docs_site.py` (below)
  after any rename.
- Links inside `docs/` are relative (`[reconstruction](reconstruction.md)`, `../guides/index.md`).
- Source pointers that are not links, as in a chapter's Implementation section, are repo-relative code spans:
  `src/main/volume/simple_reconstructor.f90`. They name code, never the record.
- From `AI_notes/` into `docs/`, link relatively so GitHub browsing works (`../../docs/installation.md` from
  `AI_notes/guides/`). Skills, `CLAUDE.md` and source comments name the page as a code span,
  `docs/algorithms/<page>.md`.
- Math is MathJax through `pymdownx.arithmatex` (generic). Formulas and typeset symbols (Greek letters,
  sub- and superscripts, fractions, norms) are `$...$` inline and `$$` display, the `$$` on lines of their own.
  Multi-line equations use `\begin{aligned}...\end{aligned}` with `&=` and `\\`. Write `\mathrm{FSC}`,
  `V_{\mathrm{mean}}`, `^{\mathsf T}`, `\lVert x\rVert`, and `\lvert C\rvert` in inline math (a bare `|` in a
  table row splits the cell).
- Code spans stay code: parameters and their values or conditions (`ml_reg=yes`, `nstates >= 3`), program
  names, routines, program variables (`sigma2`, `tau2`), files and paths, ranges such as `[0, 1]`, `r x r`.
  Fences: `shell` for commands a user runs, `text` for lists, diagrams and captured output, never for an equation.
- An algorithm chapter keeps the outline Problem, Model, Algorithm, Rationale, Implementation, with source
  pointers only in Implementation, for a reader who has not opened the source tree (`docs/algorithms/README.md`).
- A `docs/` page is a living doc: it uses the current program, parameter and file names (`CLAUDE.md`). A change
  that removes or renames a parameter, backend, program or file named on a page updates the page in the same
  change: `rg -n '<old name>' docs`. Captured output in a tutorial is a record of a run; refresh or date it,
  never edit its numbers by hand.
- References to the old paths: living documents (skills, `CLAUDE.md`, policies, planned notes) point at the
  new ones; dated records (`AI_notes/notes/{completed,rejected}/`) keep the path they were written with.

## Merging edits made at the old paths

Upstream commits written before the moves edit `doc/algorithms/...`, `doc/user_guide/...` or other paths under `doc/`. `git pull`
follows the rename for most files; on a conflict, upstream's wording wins (it tracks the code) and the
conflicting hunk gets this page's style: math, GitHub URLs, and the link targets as they are named in
upstream's tree. Text that merged cleanly in a conflicted file may still carry backtick math; restyle it in a
separate change. After the merge, run the checks below: a page upstream added under `doc/` shows up as a
`doc_layout` problem and moves with `mv` (to `docs/` or `AI_notes/`, by its reader) plus a line on its landing
page.

## Check

- `python3 .github/skills/simple-docs-site/scripts/check_docs_site.py` from the repo root: GitHub links
  whose target is missing from the tree, unbalanced `$$` fences, agent files inside `docs/`, a `CLAUDE.md` or
  `media/` that `mkdocs.yml` does not exclude, a page the `nav:` leaves out or names without its file. Standard
  library only; exits 1 on a problem. The static gate's `human_docs` and `doc_layout` (`scripts/house/`) check
  the labels, the relative links and the folders.
- `mkdocs build --strict -d /tmp/simple-site` from the repo root, after
  `pip install mkdocs-material pymdown-extensions` (what CI installs). `--strict` fails on a relative link to a
  missing page or out of `docs/`. CI deploys with `mkdocs gh-deploy --force`, which is not strict, so a
  warning reaches the site unless the build is run before pushing. Without `mkdocs-material`, a copy of
  `docs/` and `mkdocs.yml` with the theme set to `mkdocs` still checks the links.
- Keep the built site out of the checkout (`/site/` is ignored; build elsewhere anyway).

## See also

`mkdocs.yml`, `.github/workflows/docs_build_and_deploy.yml`, `docs/algorithms/README.md` (outline and
conventions of the chapters); the subsystem skill that owns what a chapter describes (`simple-refine3d`,
`simple-main-volume`, `simple-main-flex`, ...) for checking a page against the code.
