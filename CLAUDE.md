# SIMPLE

SIMPLE is a scientific cryo-EM application platform: a large modern-Fortran
application with established ownership boundaries, generated metadata, and
workflow-specific orchestration layers. Treat it as an application platform,
not a narrow library.

## Use the repo skills

Skills live in `.claude/skills/` (a symlink to `.github/skills/`, shared with
Copilot). Each folder's `CLAUDE.md` imports its guide when a file in that
folder or a subfolder is first read. `src/CLAUDE.md` imports
`simple-modern-fortran`. Edit the `SKILL.md`,
never the importing `CLAUDE.md`; `scripts/simple_check.py guide_imports` (fast gate)
catches a broken import, which Claude Code otherwise drops silently. Select the
narrowest applicable workflow skill before editing code.

- `simple-architecture`: read first when a task spans multiple subsystems.
- `simple-modern-fortran`: Fortran style, lifecycle, generated sources, modules.
- `simple-utils` maps the owners of shared utilities and test support under `src/utils/`.
- `simple-fortran-style`: declaration-block layout and `scripts/align_fortran_decls.py`;
  run it on every `.f90` you touch before handing off.
- Workflow skills: `simple-solve2d`, `simple-refine3d`,
  `simple-solve3d-importance-sampling`, `simple-cluster-cavgs-quality`,
  `simple-frac-update-trailing`, `simple-nonuniform-regularization`,
  `simple-dead-code`, `simple-docs-site`.
- Folder guides: `simple-main-<folder>` for most `src/main` folders, with
  `strategies` split into `-parallelization`, `-search` and `-probabilistic`;
  `preprocess` is in `motion`, `image_processing` in `image`, `quality` and
  `cavg_quality` in `simple-cluster-cavgs-quality`, and `refine3D` in `simple-refine3d`.

Routing:
- Multi-area task → `simple-architecture` first, then the most specific skill.
- refine3D / solve3D sampling or reconstruction → `simple-refine3d`, then the
  narrower sampling / fractional-update / nonuniform skill if the task touches
  those contracts.
- 2D workflow or class-average restoration → `simple-solve2d`.
- Streaming particle sieving / sieve rejection → read `simple-main-stream`
  and `doc/policies/sieving_and_rejection/ptcl_sieve_policy.md` before
  changing sieve lifecycle or particle-state cleanup.
- Other stream pipeline changes → read `simple-main-stream` and the matching
  policy in `doc/policies/stream/` (reference generation, 3D ingestion, pool 2D,
  IPC, restart) before changing that contract.
- `model_cavgs_rejection` / class-average quality backend →
  `simple-cluster-cavgs-quality`.
- Calling code dead, unused or test-only, or making it private, deleting or
  renaming it → `simple-dead-code` (a search is not proof).
- Writing or moving a page of the published site (`docs/`), or renaming or
  removing something a `docs/` page names → `simple-docs-site`.

Do not guess ownership from filenames. Follow the flow:
`ui -> exec -> commander -> strategy/domain object`.

`solve3D` is de novo map determination (ab initio 3D reconstruction coupled
with initial 3D refinement); `solve2D` is its 2D equivalent. Before 2026-10-03
they and their variants were named `abinitio*` (`src/main/abinitio/` is now
`src/main/solve/`), and `refine2D`, the 2D counterpart of `refine3D` whose
stages `solve2D` runs, was named `cluster2D`. The old names are not aliased
(release 4 keeps no backwards compatibility); use the new names in code and
living docs and leave the old ones in dated history docs.

## Structure

- `production/`: thin executable entrypoints (`simple_exec`, `single_exec`,
  `simple_stream`, `simple_test_exec`, `simple_private_exec`,
  `simple_persistent_worker`). `simple_test_exec`
  and the `*_tester` modules are built only with `BUILD_TESTS=ON`, the
  `compile_*.sh` default (`--exclude-tests` turns them off).
- `src/`: core static library.
- `src/main/`: application and domain logic.
- `src/defs`, `src/fileio`, `src/utils`: shared infrastructure.
- `src/main/ui`: command/parameter metadata exposed to CLI/NICE.
- `src/main/params`: command-line parsing and job descriptions, typed parameters, derived settings and validation.
- `src/main/builder`: project and toolbox construction.
- `src/main/refine3D`: 3D refinement controllers, startup and the final reconstruction shared with solve3D.
- `src/main/exec`: execution routers.
- `src/main/commanders`: high-level workflow command objects; `commanders/stream` holds the
  stream pipeline's (the p00 master and p01-p07), driving the stage types of
  `src/main/stream/stages` (the master's parts are in `src/main/stream/master`, the modules
  the stages share in `src/main/stream/shared`, the 2D pool in
  `src/main/stream/pool2D`).
- `src/main/strategies`: algorithm and execution-policy layers. In `parallelization/` the
  refine2D/refine3D strategies and the distributed master's steps (volume and class-average
  assembly, probability alignment, the sigma2 commit) are routines on the master's
  `(params, build)`; their commanders are thin `execute(cline)` wrappers. Keep new master
  work there, not in commanders.
- `src/main/solve`: the solve2D/solve3D stage controllers.
- `src/main/nu_filt`: nonuniform filtering used by volume assembly.
- `doc/`: architecture, policy, and refactoring notes — often more current than
  code comments. Check `doc/policies/*.md` and `doc/refactoring_notes/*.md`
  before refactors.
- `docs/`: the published MkDocs site (algorithm chapters, guides, command
  reference, tutorials), moved out of `doc/` on 2026-12-03 → `simple-docs-site`.
- `nice/`: optional web/UI layer.

## Engineering defaults

- Prefer existing SIMPLE patterns over new abstractions.
- A plan for an agent (a note under `doc/implementation_notes/planned/` or
  `doc/refactoring_notes/planned/`) follows `doc/how2s/how2write_agent_plans.md`:
  pinned base, numbered quantified decisions, an exit per phase, floors tagged by
  origin and frozen before the run they judge, a file table, stop conditions.
- Keep changes scoped to the owning subsystem; avoid broad refactors while
  fixing a narrow behavior.
- Preserve dirty worktree changes that are not part of the task.
- Use `rg` / `rg --files` first when searching.
- Use direct, local Fortran APIs and structured project/parameter/orientation
  helpers instead of ad hoc parsing or parallel configuration paths.
- Compile and run tests as part of the development cycle. Build incrementally in
  the existing `build/` (`make -C build -j<n>`, then `scripts/run_fast_gate.sh build`
  and `make -C build install`); `./compile_clean.sh` and `./compile_debug.sh` rebuild
  from scratch. Run the touched area's `build/bin/simple_test_exec test=unit_<area>`
  and the high-level entries a change affects; start long runs in the background.
  Report what was built and run, and the results.
- The build (option `FORTLS`, on) installs the `fortls` Fortran language server in the build tree and
  registers its Claude Code plugin for the checkout, so sessions get Fortran diagnostics and go-to-definition
  (`scripts/CMakeLists.txt`, `cmake/InstallFortls.cmake`); offline it only warns.
- Python the build or the fast gate runs uses the standard library and nothing newer than the
  floor in the top-level `CMakeLists.txt` (`find_package(Python3 3.7 ...)`); newer raises the floor
  (`doc/policies/test_environment_policy.md`, section 4.5). Passing on macOS does not show a breach.
- Never push; commit only when the maintainer asks for it. By default leave changes in the
  working tree and say which are ready. An asked-for commit adds the paths it covers (never the
  maintainer's own `.claude/settings.json` unless asked) and carries no attribution line.
  Unattended runs never commit.

## Layering and project I/O

`doc/policies/layering_and_project_ownership_policy.md` is the rule set; read it
before adding or changing a commander, a strategy routine, a worker step or any
code that reads or writes an `sp_project`. Its section 8 lists where the code does
not follow it yet; do not add to that list.

- Search for the step before writing it (`rg` the verb and the data it touches);
  extend an existing routine, never copy its frame.
- A part of a stage that another workflow or the master runs is a strategy
  routine on the caller's `(params, build)` with a `run_<x>(cline)` entry; its
  commander is a thin `execute(cline)` wrapper. A strategy never calls a
  commander for a part of a stage.
- One project owner per run: workers read the file and write part files, never
  the project; the master merges in memory and writes the changed segments once
  per iteration. Do not read what `build` already holds.
- Shared project state (even/odd halves, the sample, sigma2) has one maker and
  verifying consumers (`ensure_field_halves`).

## Fortran conventions

- Use `use ..., only: ...` imports.
- Match local module, submodule, type-bound procedure, and lifecycle conventions.
- Preserve `new`/`kill` symmetry for stateful types.
- Keep orchestration in commanders/strategies and numerical work in domain modules.
- Reuse `parameters`, `cmdline`, `builder`, project, and orientation APIs.
- Before writing a small helper, find its owner in `.github/skills/simple-modern-fortran/references/library_owners.md`;
  extend the owner instead of copying. Workflow constants go in `src/defs/simple_defs_<domain>.f90`, not in commanders
  and not in the defs modules `simple_core_module_api` re-exports.
- In commanders, normalize and validate `cmdline` before `params%new(cline)`.
- For CLI/UI-visible behavior, update the owning parameter, parser, UI metadata,
  commander, exec router, and project/reporting paths consistently.
- Argument metadata and git-hash sources may be generated during builds — check
  for generated sources before assuming a handwritten file is authoritative.

## Compile time

`doc/policies/compile_time_policy.md` is the rule set; follow it in every change.
- No large type (`parameters`, `cmdline`, a stage, a sieve) as a plain component:
  make it `allocatable`, allocated before its constructor and released in `kill`.
  Never copy a whole `parameters`; copy the fields you need.
- In testers, declare large objects `class(T), allocatable` and `allocate` them.
- Module-level imports only for what the module itself needs, with `only:`; no
  new umbrella modules or re-exports.
- No new CMake targets for subsets of sources, no per-file compile options for
  SIMPLE-owned code (fix warnings in code), no new global optimization flags
  without a run-time benchmark.
- Claim a compile-time gain only from a like-for-like `scripts/profile_build.sh`
  comparison.

## Maintaining this config

Propose small, incremental updates to `.github/skills/` (and this file) after
significant tasks when a pattern or guardrail is worth capturing. Apply skill
edits only when explicitly requested or approved. Keep updates concise and
aligned with observed repository practice.
