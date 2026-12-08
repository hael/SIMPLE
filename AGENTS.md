# SIMPLE Agent Instructions

These instructions apply to the entire repository.

## Guidance Locations

- `.github/copilot-instructions.md` - repository instructions and path-specific guidance.
- `.codex/AGENTS.md` - generated maps, workflow notes, and agent-facing references when deliberately force-added to Git.

## Initialize Before Editing

1. Inspect the current branch and worktree with:
   `git branch --show-current` and `git status --short --branch`.
2. Read `.github/copilot-instructions.md`.
3. Read every applicable file under `.github/instructions/`.
4. Read the smallest relevant set of repository skills under `.github/skills/`. For Fortran changes, always read `.github/skills/simple-modern-fortran/SKILL.md`.
5. Normalize the current branch name by replacing `/` with `-`, then read `.codex/branch-context/<normalized-branch>.md` when that file exists.
6. Read relevant workflow notes under `.codex/` before building or testing.

Branch-context files are local development memory and may describe work that is not present in another checkout. Verify important claims against current source and Git history.

## Repository Boundaries

- Keep orchestration in controllers, commanders, and strategies.
- Keep numerical algorithms in their owning domain modules.
- Reuse `parameters`, `cmdline`, `builder`, and existing lifecycle methods.
- Before writing a small helper, find its owner in `.github/skills/simple-modern-fortran/references/library_owners.md`;
  extend the owner instead of copying. Workflow constants go in `src/defs/simple_defs_<domain>.f90`, not in commanders
  and not in the defs modules `simple_core_module_api` re-exports.
- Keep workflow changes aligned with the owning UI, execution, commander, strategy, and domain layers.
- Follow `doc/policies/compile_time_policy.md`: large types are allocatable components, never
  plain ones; no whole-`parameters` copies; large test locals are `class(T), allocatable`;
  module-level imports only for what the module needs; no new CMake targets for subsets of
  sources and no per-file compile options for SIMPLE-owned code.

## Development Notes

- When work needs a pre-implementation design record, create one concise,
  living note that contains the contract, implementation plan, review findings,
  and validation criteria.
- Do not create parallel specification and plan documents for the same
  development unless the user explicitly requests separate documents.
- Update the single note as the design is reviewed and implemented; rely on Git
  history instead of retaining redundant companion notes.

## Tests

- The rules are `doc/policies/test_environment_policy.md`. A test can fail: it ends in
  `simple_test_utils` assertions whose failure reaches the exit status. A program that only runs,
  prints or wraps commanders is not a test.
- A unit test is a `simple_<thing>_tester.f90` next to the code it tests, registered as a
  sub-suite of an area suite; `simple_test_exec` is the only test executable. No standalone test
  programs and no scratch programs in a test area: scratch work lives in a local git worktree.
- Expected values come from outside the code under test (closed forms, brute force, an emulation);
  seeds are fixed; tests leave no files behind.
- `./compile_debug.sh` builds and runs the fast gate (a 60 s budget whose overruns only warn;
  failed entries fail it); every `compile_*.sh` builds the tests and runs the gate unless given
  `--exclude-tests`. Running it
  before a push to master is strongly recommended, not enforced: a push that only moves code to
  another machine may skip it (policy, section 3.4). `python3 scripts/simple_check.py --verbose test_registry`,
  `python3 scripts/simple_check.py --verbose flex_dag`, and `python3 scripts/simple_check.py descr` check the
  registrations, FLEX dependency DAG, and Fortran file headers/source-unit boundaries without compiling.
- Python the build or the fast gate runs uses the standard library and nothing newer than the
  floor in the top-level `CMakeLists.txt` (`find_package(Python3 3.7 ...)`); newer raises the floor
  (policy, section 4.5). Passing on macOS does not show a breach.
- The number of CTest entries is fixed by `SIMPLE_CTEST_BUDGET` in `production/CMakeLists.txt`;
  configuration fails on a mismatch. Adding or removing an entry changes the budget and the counts
  in the policy's "process budget" paragraph in the same change. High-level entries are also rows of
  `src/main/commanders/test/simple_test_registry.f90`, which `simple_test_exec test=nightly`,
  `test=profile` and `test=identity` run.

## Git and Validation

- Preserve unrelated user changes.
- Compile and run tests as part of the development cycle. Build incrementally in the existing
  `build/` (`make -C build -j<n>`, then `scripts/run_fast_gate.sh build` and
  `make -C build install`); `./compile_clean.sh` and `./compile_debug.sh` rebuild from scratch.
  Run the touched area's `build/bin/simple_test_exec test=unit_<area>` and the high-level entries
  a change affects; start long runs in the background. Report what was built and run, and the
  results.
- Never push; commit only when the maintainer asks for it. By default leave changes in the working
  tree and say which are ready. An asked-for commit adds the paths it covers and carries no
  attribution line. Unattended runs never commit.
- Do not claim Linux/BOX tests passed unless their output was actually observed.
- Record verified branch milestones and outstanding tests in the matching `.codex/branch-context/` note.
