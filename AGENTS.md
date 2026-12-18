# SIMPLE

SIMPLE is a scientific cryo-EM application platform: a large modern-Fortran application with established
ownership boundaries, generated metadata, and workflow-specific orchestration layers. Treat it as an
application platform, not a narrow library.

## Where the decisions are

<!-- house:block Where the decisions are -->
These instructions bind every agent and every developer. `CLAUDE.md` and `.github/copilot-instructions.md`
only point here. The passages between `house` marks, like this one, are the same in SIMPLE, XEMA and
mlx-fortran: their text is in `scripts/house/agents_blocks.md`, SIMPLE holds the master copy, and the static
gate fails on an edit made here.

A policy states the contract the code keeps, this file states how work is done, and a skill is the summary
for a kind of task. Where a skill differs from the other two, they hold, and the difference is a defect to
fix first. Where a document differs from the code, find out which is wrong before you change either.

The documentation has two areas, one per reader (`scripts/house/documentation_policy.md`). `AI_notes/` is the
record the agents keep for each other and the maintainer: `policies/` (the contracts, indexed in its `README.md`),
`specification/` (the code as built: `architecture_principles.md`, the register of the rules the three share; the
glossary; the generated code map), `notes/` (one note per piece of work, in `planned/`, `completed/` or `rejected/`)
and `guides/` (how work is done here). Work that needs a design before code gets one living note with the contract,
the plan, the review findings and the validation criteria. `docs/` holds the pages for people who use the code,
review its method or start to contribute; they carry no dates, status or paths into the record. A change users can
see is written for both: in full in the record, in `docs/` as a user needs it.
<!-- house:end -->

- `AI_notes/README.md`: the map of the record. `AI_notes/specification/architecture_principles.md` says what was
  adopted, adapted or rejected of the shared rules, why, and what is still open.
- `AI_notes/policies/` and `AI_notes/notes/` are often more current than code comments: check them before a
  refactoring. `AI_notes/notes/README.md` indexes the open work; no parallel specification and plan documents
  unless the maintainer asks for them.
- `AI_notes/guides/how2write_agent_plans.md`: how a plan for an agent is written: pinned base, numbered quantified
  decisions, an exit per phase, floors tagged by origin and frozen before the run they judge, a file table,
  stop conditions.
- `docs/`: the published MkDocs site (algorithm chapters, guides, command reference, tutorials; skill
  `simple-docs-site`). `docs/media/` holds the sources of figures and slides, off the site.
- `AI_notes/specification/`: the generated map, `code_base_map.md`, and the indexes of modules, procedures and symbols
  in `fortran-indexes/`. After a relevant change run
  `perl scripts/generate_codeoverview.pl --root . --out AI_notes/specification/code_base_map.md` and
  `perl scripts/tools/gen_fortran_indexes.pl --root src --out AI_notes/specification/fortran-indexes`. A map is no
  authority: verify an important claim in the source, the production caller and the Git history.

## Before editing

<!-- house:block Before editing -->
1. See where the tree is: `git --no-optional-locks status --short --branch` and
   `git --no-optional-locks log --oneline -10`. The maintainer's uncommitted work is in the tree: preserve
   it, and do not report it as yours.
2. Read the narrowest skill for the task, and the policy it names. For Fortran, read
   `scripts/house/fortran_policy.md` and the repository's modern-fortran skill.
3. Find the owner of what you change in the generated code map, then with `rg`. Do not guess ownership from
   file names.
<!-- house:end -->

4. A checkout may hold local notes that Git ignores: `.codex/AGENTS-local.md`, and
   `.codex/branch-context/<branch>.md` with `/` in the branch's name written as `-`. Read them when they exist,
   and verify what they claim: they may describe work this checkout does not have. Record a branch's verified
   milestones and outstanding tests in its note. Machine-specific paths and private infrastructure belong there,
   never in this file.

## Use the repo skills

Skills live in `.claude/skills/` (a symlink to `.github/skills/`, shared with Copilot and Codex). Each folder's
`CLAUDE.md` imports its guide when a file in that folder or a subfolder is first read; `src/CLAUDE.md` imports
the shared Fortran policy and `simple-modern-fortran`. Edit the `SKILL.md`, never the importing `CLAUDE.md`:
Claude Code drops a broken import without a word, and `scripts/simple_check.py guide_imports` catches it.

- `simple-architecture`: read first when a task spans multiple subsystems.
- `simple-modern-fortran`: SIMPLE's own Fortran rules, generated sources, OpenMP, testers.
- `simple-utils` maps the owners of shared utilities and test support under `src/utils/`.
- `simple-fortran-style`: declaration layout and `scripts/house/align_fortran_decls.py`.
- Workflow skills: `simple-solve2d`, `simple-refine3d`, `simple-solve3d-importance-sampling`,
  `simple-cluster-cavgs-quality`, `simple-frac-update-trailing`, `simple-nonuniform-regularization`,
  `simple-dead-code`, `simple-docs-site`.
- Folder guides: `simple-main-<folder>` for most `src/main` folders, with `strategies` split into
  `-parallelization`, `-search` and `-probabilistic`; `preprocess` is in `motion`, `image_processing` in `image`,
  `quality` and `cavg_quality` in `simple-cluster-cavgs-quality`, and `refine3D` in `simple-refine3d`.

Routing:
- Multi-area task → `simple-architecture` first, then the most specific skill.
- refine3D / solve3D sampling or reconstruction → `simple-refine3d`, then the narrower sampling /
  fractional-update / nonuniform skill if the task touches those contracts.
- 2D workflow or class-average restoration → `simple-solve2d`.
- Streaming particle sieving / sieve rejection → read `simple-main-stream` and
  `AI_notes/policies/sieving_and_rejection/ptcl_sieve_policy.md` before changing sieve lifecycle or particle-state
  cleanup.
- Other stream pipeline changes → read `simple-main-stream` and the matching policy in `AI_notes/policies/stream/`
  (reference generation, 3D ingestion, pool 2D, IPC, restart) before changing that contract.
- `model_cavgs_rejection` / class-average quality backend → `simple-cluster-cavgs-quality`.
- Calling code dead, unused or test-only, or making it private, deleting or renaming it → `simple-dead-code`.
- Writing or moving a page of the published site (`docs/`), or renaming or removing something a `docs/` page
  names → `simple-docs-site`.

The flow of a command is `ui -> exec -> commander -> strategy/domain object`; follow it to find an owner.

`solve3D` is de novo map determination (ab initio 3D reconstruction coupled with initial 3D refinement); `solve2D`
is its 2D equivalent. Before 2026-10-03 they and their variants were named `abinitio*` (`src/main/abinitio/` is
now `src/main/solve/`), and `refine2D`, the 2D counterpart of `refine3D` whose stages `solve2D` runs, was named
`cluster2D`. The old names are not aliased (release 4 keeps no backwards compatibility); use the new names in
code and living docs and leave the old ones in dated history docs.

## Structure

- `production/`: thin executable entrypoints (`simple_exec`, `single_exec`, `simple_stream`, `simple_test_exec`,
  `simple_private_exec`, `simple_persistent_worker`). `simple_test_exec` and the `*_tester` modules are built only
  with `BUILD_TESTS=ON`, the `compile_*.sh` default (`--exclude-tests` turns them off).
- `src/`: core static library.
- `src/main/`: application and domain logic.
- `src/defs`, `src/fileio`, `src/utils`: shared infrastructure.
- `src/main/ui`: command/parameter metadata exposed to CLI/NICE.
- `src/main/params`: command-line parsing and job descriptions, typed parameters, derived settings and validation.
- `src/main/builder`: project and toolbox construction.
- `src/main/refine3D`: 3D refinement controllers, startup and the final reconstruction shared with solve3D.
- `src/main/exec`: execution routers.
- `src/main/commanders`: high-level workflow command objects; `commanders/stream` holds the stream pipeline's
  (the p00 master and p01-p07), driving the stage types of `src/main/stream/stages` (the master's parts are in
  `src/main/stream/master`, the modules the stages share in `src/main/stream/shared`, the 2D pool in
  `src/main/stream/pool2D`).
- `src/main/strategies`: algorithm and execution-policy layers. In `parallelization/` the refine2D/refine3D
  strategies and the distributed master's steps (volume and class-average assembly, probability alignment, the
  sigma2 commit) are routines on the master's `(params, build)`; their commanders are thin `execute(cline)`
  wrappers. Keep new master work there, not in commanders.
- `src/main/solve`: the solve2D/solve3D stage controllers.
- `src/main/nu_filt`: nonuniform filtering used by volume assembly.
- `scripts/`: the build, the gates and the tools. `house/` holds what SIMPLE, XEMA and mlx-fortran share: the
  checks, the Fortran policy and the common passages of this file. SIMPLE has the master copy; a change there is
  stamped and copied to the other two (`scripts/house/check.py --stamp`, `--copy-to`; skill
  `simple-architecture`).
- `AI_notes/`: the record (policies, specification, notes, guides for agents); `docs/`: the published site.
- `nice/`: optional web/UI layer.

## Working rules

<!-- house:block Working rules -->
- Prefer the repository's existing patterns over new abstractions. Keep a change inside the part of the code
  that owns it: a narrow fix is not a refactoring.
- Preserve changes in the working tree that are not part of the task.
- Before writing a helper, look for its owner and extend it. A second copy of a routine is a defect.
- A second code path for the same computation needs a measured gain above 30 %.
- Whether new behaviour sits behind an opt-in key, and what its default is, is decided case by case with the
  maintainer. Where there is a key, validate it and test both of its paths.
- Delete dead code when you find it, with the tests that exist only for it. That code is dead is proved by the
  compiler, not by a search.
- A generated file is never edited: change its generator or its input.
- Python that the build or the gate runs uses the standard library and nothing newer than 3.7.
- A rule that reading can check gets its check in the same change, with a planted violation shown to fail. The
  findings it still allows are counted in a ledger, and a count may only fall. A rule that holds for SIMPLE,
  XEMA and mlx-fortran alike goes into SIMPLE's `scripts/house/` and is copied from there.
- Never claim a result you do not have. Say what was built and run, with the results, and what is unverified.
<!-- house:end -->

## Rules of this repository

### Layering and project I/O

`AI_notes/policies/layering_and_project_ownership_policy.md` is the rule set; read it before adding or changing a
commander, a strategy routine, a worker step or any code that reads or writes an `sp_project`. Its section 8
lists where the code does not follow it yet; do not add to that list.

- Keep orchestration in commanders, controllers and strategies, and numerical work in domain modules.
- Search for the step before writing it (`rg` the verb and the data it touches); extend an existing routine, never
  copy its frame.
- A part of a stage that another workflow or the master runs is a strategy routine on the caller's
  `(params, build)` with a `run_<x>(cline)` entry; its commander is a thin `execute(cline)` wrapper. A strategy
  never calls a commander for a part of a stage.
- One project owner per run: workers read the file and write part files, never the project; the master merges in
  memory and writes the changed segments once per iteration. Do not read what `build` already holds.
- Shared project state (even/odd halves, the sample, sigma2) has one maker and verifying consumers
  (`ensure_field_halves`).

### Parameters, command line and interface

- Reuse `parameters`, `cmdline`, `builder`, project, and orientation APIs instead of ad hoc parsing or parallel
  configuration paths.
- In commanders, normalize and validate `cmdline` before `params%new(cline)`.
- For CLI/UI-visible behavior, update the owning parameter, parser, UI metadata, commander, exec router, and
  project/reporting paths consistently.
- Argument metadata and git-hash sources may be generated during builds: check for generated sources before
  assuming a handwritten file is authoritative.

## Fortran conventions

<!-- house:block Fortran conventions -->
`scripts/house/fortran_policy.md` is the rule set of the three repositories. The rules broken most easily:

- Every import is `use ..., only:`, and `implicit none` stands in every module. A library module lists its
  exports in one `public ::` block followed by a bare `private`; a module of constants exports all it holds.
- One module or submodule per file, named like the file, opened by one `!@descr:` line.
- Comments open with `!`, without Doxygen markup (`!>`, `!<`, `\brief`). They are short, say why, and cite no
  document, plan, decision or date.
- No `block`, no `goto`, no operator interface blocks. Constants are written in CAPITALS.
- Stateful types have `new` and an idempotent `kill`. Required arguments come before optional ones.
- Fortran does not short-circuit: a guard and the access it protects never share one expression.
- Run the repository's formatters on every Fortran file you touched, and on no other.
<!-- house:end -->

SIMPLE's own, with the rest in `simple-modern-fortran`:

- Match local module, submodule, type-bound procedure, and lifecycle conventions.
- Before writing a small helper, find its owner in
  `.github/skills/simple-modern-fortran/references/library_owners.md`. Workflow constants go in
  `src/defs/simple_defs_<domain>.f90`, not in commanders and not in the defs modules `simple_core_module_api`
  re-exports.
- The formatter is `scripts/house/align_fortran_decls.py`.
- No large type (`parameters`, `cmdline`, a stage, a sieve) as a plain component. Never copy a whole `parameters`;
  copy the fields you need. In testers, declare large objects `class(T), allocatable` and `allocate` them.

## Building and testing

<!-- house:block Building and testing -->
- Building and testing are part of the work, not left for the maintainer. Long runs go in the background.
- `scripts/check_tree.sh` is the static gate: every check that needs no compiler, in seconds. Every build
  script runs it first and stops on a broken rule, and `.github/workflows/static_gate.yml` runs it on every
  push. Run it before you hand work over.
- A test can fail, and its failure reaches the exit status. Expected values come from outside the code under
  test, seeds are fixed, and tests leave no files behind. The number of test processes is budgeted: add checks
  to an existing suite before adding a process. `test_environment_policy.md` is the rule set.
- A check that comes with a fix is shown to fail without it.
- A warning is fixed in the code, never silenced. `compile_time_policy.md` is the rule set for targets, flags
  and imports.
<!-- house:end -->

- Build incrementally in the existing `build/`: `make -C build -j<n>`, then `scripts/run_fast_gate.sh build` and
  `make -C build install`. `./compile_clean.sh` and `./compile_debug.sh` rebuild from scratch.
- Run the touched area's `build/bin/simple_test_exec test=unit_<area>` and the high-level entries a change
  affects. Do not claim that tests passed on Linux unless you saw their output.
- The fast gate is part of every `compile_*.sh` build unless it is given `--exclude-tests`: a 60 s budget whose
  overruns only warn; failed entries fail it. Running it before a push to master is strongly recommended, not
  enforced: a push that only moves code to another machine may skip it (test policy, section 3.4).
- A test ends in `simple_test_utils` assertions; a program that only runs, prints or wraps commanders is not a
  test. A unit test is a `simple_<thing>_tester.f90` next to the code it tests, registered as a sub-suite of an area
  suite; `simple_test_exec` is the only test executable. No standalone test programs and no scratch programs in a
  test area: scratch work lives in a local git worktree.
- `SIMPLE_CTEST_BUDGET` in `production/CMakeLists.txt` fixes the number of CTest entries. Adding or removing one
  changes it and the counts in the policy's "process budget" paragraph in the same change. High-level entries are
  also rows of `src/main/commanders/test/simple_test_registry.f90`, which `simple_test_exec test=nightly`,
  `test=profile` and `test=identity` run.
- The Python floor is set in the top-level `CMakeLists.txt` (`find_package(Python3 3.7 ...)`), and newer raises it
  (test policy, section 4.5). Passing on macOS does not show a breach.
- No new CMake targets for subsets of sources, no per-file compile options for SIMPLE-owned code, no new global
  optimization flags without a run-time benchmark. Claim a compile-time gain only from a like-for-like
  `scripts/profile_build.sh` comparison.
- The build (option `FORTLS`, on) installs the `fortls` Fortran language server in the build tree and registers its
  Claude Code plugin for the checkout, so sessions get Fortran diagnostics and go-to-definition
  (`scripts/CMakeLists.txt`, `cmake/InstallFortls.cmake`); offline it only warns.

## Version control

<!-- house:block Version control -->
- Git is read-only by default: `status`, `log`, `diff`, `show`, `blame`, `grep` and `ls-files`, with
  `--no-optional-locks`. Never `stash`, `checkout`, `switch`, `restore`, `reset`, `clean`, `merge`, `rebase`,
  `cherry-pick` or `revert`, not even for a moment: a `stash` has undone uncommitted work before.
- Leave every change unstaged in the working tree, where the maintainer reviews it, and say which changes are
  ready. A rename or deletion the change needs is done with plain `mv` or `rm`, or described for the maintainer.
- Commit only when the maintainer asks for that commit. Add the paths it covers by name, never with a wildcard
  or `-A`, and never the maintainer's own `.claude/settings.json` unless asked. Write no attribution line.
- Never push. An unattended run never commits.
<!-- house:end -->

## Maintaining these instructions

<!-- house:block Maintaining these instructions -->
After a significant task, propose a small update where a pattern or a trap is worth keeping: a contract in its
policy, a way of working here, a summary in the skill, the reason in the register, with a check where reading can
check it. Edit a skill only when the maintainer asks for it or approves it. Keep the texts short and true to what
the repository does; dates, measurements and rejected alternatives belong in the records, not here.
<!-- house:end -->
