---
name: simple-docs-site
description: Use when writing, moving or editing SIMPLE's published documentation under docs/ (the MkDocs site at hael.github.io/SIMPLE - algorithm chapters, guides, command reference, tutorials, release notes, installation), when a code change renames or removes something a docs/ page names, when linking between docs/ and doc/, src/ or a skill, or when merging upstream edits made at the pre-2026-12-03 paths doc/algorithms, doc/user_guide or doc/release_notes.
---

# `docs/`: the published documentation site

Since 2026-12-03 (`6c794fca8`) the reader-facing documentation lives in `docs/`. MkDocs Material builds it
(`mkdocs.yml`, `docs_dir: docs`) and `.github/workflows/docs_build_and_deploy.yml` deploys it to
https://hael.github.io/SIMPLE/ on every push to `master` that touches `docs/**` or `mkdocs.yml`. `doc/`
stays the developer tree (policies, implementation and refactoring notes, how2s, code overview, glossary,
developer onboarding) and is not published.

## Where a page goes

| Content | Location (landing page) |
| --- | --- |
| Algorithm chapters: estimators, models, rationale | `docs/algorithms/` (`README.md`); heterogeneity in `heterogeneity_analysis/` |
| Task-oriented guides | `docs/guides/` (`index.md`) |
| One page per command: inputs, options, outputs, limitations | `docs/reference/` (`index.md`) |
| Dataset walk-throughs | `docs/tutorials/<dataset>/index.md`, images in `images/` |
| Release notes, installation, home page | `docs/release_notes/`, `docs/installation.md`, `docs/index.md` |
| Logo, CSS, MathJax setup | `docs/assets/images/`, `docs/stylesheets/extra.css`, `docs/javascripts/mathjax.js` |

Moved on 2026-12-03: `doc/algorithms/**` to `docs/algorithms/**`; `doc/user_guide/user_guide.md` to
`docs/guides/project_workflows.md`; `doc/user_guide/simulated_workflows.md` and
`doc/relocating_project_data.md` to `docs/guides/`; the six command pages of `doc/user_guide/`
(`reconstruct3D_wave`, `reproject`, `simulate_movie`, `simulate_particles`, `simulate_scattering`,
`update_project`) to `docs/reference/`; `doc/release_notes/` to `docs/release_notes/`; `doc/index.md` and
`doc/installation.md` rewritten as `docs/index.md` and `docs/installation.md`. Nothing is left at the old paths.

`mkdocs.yml` has no `nav:`: the sidebar is the directory tree, a section's landing page is its `index.md`
(`README.md` in `algorithms/`), and `use_directory_urls: false` serves `page.md` as `page.html`. A new page is
also listed, with one line, on its section's landing page (`docs/algorithms/README.md` keeps reading order).

## Rules

Silent ones first.

- Every `.md` under `docs/` is published. Never put a `CLAUDE.md`, `AGENTS.md`, plan, scratch note or
  agent file there; plans go to `doc/implementation_notes/planned/` (`doc/how2s/how2write_agent_plans.md`).
- A link from `docs/` to anything outside it (`src/`, `doc/`, `LICENSE`, `cmake/`) is an absolute URL:
  `https://github.com/hael/SIMPLE/blob/master/<path>` for a file, `.../tree/master/<path>` for a folder.
  A relative link out of `docs/` breaks on the site. Nothing checks an absolute URL, and files are renamed
  (2026-12: `reconstruct3D_pcg_policy.md` became `reconstruct3D_policy.md`, `simple_rec3D_pcg_strategy.f90`
  became `simple_rec3D_exec.f90`), so run `scripts/check_docs_site.py` (below) after any rename.
- Links inside `docs/` are relative (`[reconstruction](reconstruction.md)`, `../guides/index.md`).
- Source pointers that are not links, as in a chapter's Implementation section, are repo-relative code spans:
  `src/main/volume/simple_reconstructor.f90`, `doc/policies/3D/refine3D_policy.md`.
- From `doc/` into `docs/`, link relatively so GitHub browsing works (`../../docs/installation.md` from
  `doc/how2s/`). Skills, `CLAUDE.md` and source comments name the page as a code span, `docs/algorithms/<page>.md`.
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
- References to the old paths: living documents (skills, `CLAUDE.md`, policies, planned notes, source comments)
  point at `docs/...`; dated records (`doc/implementation_notes/{completed,rejected}/`,
  `doc/refactoring_notes/completed/`) keep the path they were written with.

## Merging edits made at the old paths

Upstream commits written before the move edit `doc/algorithms/...` and `doc/user_guide/...`. `git pull`
follows the rename for most files; on a conflict, upstream's wording wins (it tracks the code) and the
conflicting hunk gets this page's style: math, GitHub URLs, and the link targets as they are named in
upstream's tree. Text that merged cleanly in a conflicted file may still carry backtick math; restyle it in a
separate change. After the merge, run the checks below: a chapter upstream added at an old path shows up as a
problem and moves with `git mv` plus a line on the landing page.

## Check

- `python3 .github/skills/simple-docs-site/scripts/check_docs_site.py` from the repo root: GitHub links
  whose target is missing from the tree, unbalanced `$$` fences, agent files inside `docs/`, pages recreated
  at the old paths. Standard library only; exits 1 on a problem.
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
