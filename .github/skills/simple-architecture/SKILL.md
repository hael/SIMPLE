---
name: simple-architecture
description: Use when working anywhere in the SIMPLE repository and you need a high-level architectural map of the cryo-EM platform, including the relationship between production executables, the src core library, src/main subsystems, the strategy-owned distributed masters, the simple_test_exec test environment (fast gate, test registry, nightly/profile/identity), scripts, docs, and the NICE layer.
---

# SIMPLE Architecture

Use this skill first when the request spans multiple parts of SIMPLE.

## Mental Model

SIMPLE is a scientific application platform, not a narrow library.

- `production/` contains thin executable entrypoints: `simple_exec`, `single_exec`, `simple_stream`, `simple_test_exec`, `simple_private_exec` (worker steps, dispatched in `simple_private_exec_driver.f90`) and `simple_persistent_worker`.
- `src/` builds one large static core library (no CMake targets for subsets of the sources).
- `src/main/` groups application and domain sources by owner. The `solve/` and `refine3D/`
  folders hold their workflow controllers.
- `src/fileio/`, `src/utils/`, and `src/defs/` provide shared infrastructure.
- `AI_notes/` is the record (policies, notes, the register, the generated code map) and is often more useful
  than comments in code; `docs/` is the published site for people.
- `AI_notes/specification/glossary.md` names the recurring concepts and their code names (even/odd half, state 0, `box_crop`,
  `kfromto`, segments, `sampled`/`updatecnt`, `_8`, `l_`, ...); new code uses its terms.
- `nice/` is the optional web/UI layer.

## Runtime Layering

Read these first for end-to-end flow:

1. `production/simple_exec.f90`
2. `src/main/apis/simple_exec_api.f90`
3. `src/main/params/simple_cmdline.f90`
4. `src/main/ui/simple_ui.f90`
5. `src/main/exec/simple_exec_<topic>.f90`
6. `src/main/params/simple_parameters.f90`
7. `src/main/builder/simple_builder.f90`

The common pattern is:

`executable -> API aggregator -> UI/CLI lookup -> exec router -> commander -> strategy/domain objects -> file/project/image/reconstruction objects`

Rules for the layers, for where each kind of step lives (program, master step, worker
step) and for project reads and writes: `AI_notes/policies/layering_and_project_ownership_policy.md`.

Import tiers, bottom to top: foundation, primitives, run state, methods, workflows, programs. Modules of one
tier use each other freely; none imports from a tier above its own. File a module by what it needs, not by its
name. Section 2.1 of that policy has the folders; `scripts/simple_check.py import_tiers` (fast gate) enforces
it, `--table` prints the tiers and the frozen exceptions, a list that only shrinks.

Distributed `refine3D`/`refine2D`: the strategy's master owns its project; it draws
the iteration's sample (always under `refine=prob*`, otherwise when
`master_draws_sample3D/2D` holds), schedules the parts (a second time for the
`pose_cont` follow-up) and merges their documents and probabilistic readouts. Volume assembly, class-average assembly and
the sigma2 commit are strategy routines in `src/main/strategies/parallelization/`
run on the master's `(params, build)`; their commanders are thin `execute(cline)`
wrappers for command-line and worker callers. `refine=prob*` is a batch pipeline
inside `refine3D_exec`/`refine2D_exec`, the same body in shared memory and in every
part. See `AI_notes/policies/3D/refine3D_policy.md` (sections 4 and 8) and
`AI_notes/policies/2D/solve2D_policy.md`.

## Build And Docs

- Build shape: `CMakeLists.txt`, `src/CMakeLists.txt`, `production/CMakeLists.txt`, `cmake/CompilerConfig.cmake`
- `scripts/`: the static checks run behind `scripts/simple_check.py` and are modules with `NAME`, `SUMMARY`,
  `run(ctx)` and their own planted violations, never a new top-level script. A rule that holds for SIMPLE, XEMA and
  mlx-fortran alike is a module of `scripts/house/checks/` (listed in `SHARED` of `scripts/house/check.py`); a rule
  of SIMPLE alone is a module of `scripts/checks/` (listed in `LOCAL` of `scripts/house_profile.py`). SIMPLE holds
  the master copy of `scripts/house/`: after a change run `scripts/house/check.py --stamp`, then `--copy-to` each of
  the other two checkouts. The folder also holds the declaration formatter (`align_fortran_decls.py`) and
  the texts the three share: `fortran_policy.md`, `declaration_layout.md`, and the passages of `AGENTS.md` (`agents_blocks.md`; `scripts/house/check.py instructions --write` puts them in place). The profile holds the tiers and what is test code; `scripts/house_ledger.txt` holds the
  findings a rule still allows, which may only fall (`--lower` after fixing some). `scripts/house/fsrc.py` has the
  Fortran-source helpers. Source tools stay at the top
  (`fix_warnings.py`, `probe_entity_users.py`, `placeholder_audit.py`) and use
  `house.fsrc`; the CMake-run generators (`default_audit.py`, `simple_args_generator.pl`, `insert_git_commit_hash.pl`,
  `generate_codeoverview.pl`, `test_review_dossier.py`) keep their names; `scripts/tools/` holds the
  user-facing utilities (file lists, plots, parsers), installed flat into `<prefix>/scripts` (already on `PATH`).
- Generated at build time (never edit): `simple_args.f90` (accepted keys, from `simple_parameters.f90`), `simple_ui_default_values.f90` (`scripts/default_audit.py`), the git hash, and the untracked `AI_notes/specification/code_base_map.md` / `test_inventory.md`.
- Repo overview: `README.md`, `AI_notes/specification/code_base_map.md`, `AI_notes/specification/fortran-indexes/module_index.md`
- Policy docs worth checking before refactors: `AI_notes/policies/**/*.md` (including `compile_time_policy.md`, `test_environment_policy.md`, `ui_layer_policy.md`), `AI_notes/notes/{planned,completed}/`

## Tests

- Read `AI_notes/policies/test_environment_policy.md` before adding, moving or
  deleting a test.
- `simple_test_exec` is the only test executable (`BUILD_TESTS=ON`, the
  `compile_*.sh` default; `--exclude-tests` turns it off). Every test is a
  procedure in the library reached through `simple_test_exec test=<name>`.
- A unit test is a subroutine in a `simple_<thing>_tester.f90` module (or a
  submodule of the tested module, when it needs private entities) next to the
  code it tests, asserting through `simple_test_utils`, registered with
  `add_suite` in the `suites_<area>` table of
  `src/main/commanders/test/simple_commanders_test_class.f90` and listed in the
  area's `suite=` help in `src/main/ui/simple_test/simple_test_ui_class.f90`.
- A high-level test is a commander (`commanders/test/`), with a router case
  (`exec/simple_test_exec_<area>.f90`), a test-UI program, a CTest registration
  and a row in the test registry (`commanders/test/simple_test_registry.f90`).
- CTest registers one entry per suite, labels `fast`, `library`, `highlevel`,
  `platform`. `SIMPLE_CTEST_BUDGET` in `production/CMakeLists.txt` fixes their
  number and configure fails on a mismatch; checks go into existing suites.
- The 15 `fast` suites run on every `compile_*.sh` build (unless
  `--exclude-tests`) through `scripts/run_fast_gate.sh`, after
  the static gate `scripts/check_tree.sh` (`scripts/simple_check.py --list` names its checks: test registry, `!@descr:` headers and one module
  per source, FLEX dependency DAG, guide imports, final-reconstruction cleanup, command-line chain, submodule
  linkage, import tiers, visibility, only-lists, code forms, declaration layout). Before configuration the static gate
  uses `python3` if at least 3.7, otherwise the newest usable `python3.N` on PATH. `recompile.sh` prefers the
  cached `SIMPLE_PYTHON3` when executable. The fast gate uses that cached interpreter (test policy section 4.5).
  A failed gate installs nothing. `.github/workflows/static_gate.yml` runs the static gate on every push,
  whatever files it changes. `library` runs nightly; `highlevel` only when
  selected, or as a whole with `simple_test_exec test=nightly` (also
  `test=profile` over seeds and `test=identity` between run directories).
- A program that only runs commanders or prints results is not a test; keep it
  in a local git worktree (scratch branches are not pushed) or make it a
  developer-visibility program (policy section 3.4).

## Working Style

- Treat `src/main/exec` as routing/orchestration.
- Treat `src/main/commanders` as command objects and high-level workflow owners.
- Treat `src/main/strategies` as algorithm/policy execution layers.
- Treat `src/main/image`, `project`, `ori`, `pftc`, `volume`, `nu_filt`,
  `params`, `ctf`, `motion`, `opt`, `sigma2` and `flex` as core scientific subsystems.
- Expect modern Fortran patterns: modules, abstract types, type-bound procedures, generics, allocatables, submodules, OpenMP, and C interop.

## Cross-Cutting Hotspots

- `refine3D` spans `ui`, `exec`, `commanders`, `strategies`, `volume`, `project`, `pftc`, `sigma2`, and `ori`.
- `refine2D` (a public `simple_exec` program) spans `ui`, `exec`, `commanders`, `strategies`, `class`, `image`, `project`, and `stream` (the 2D pool runs distributed `refine2D`).
- `solve2D`/`solve3D` span `solve`, `commanders`, `strategies` and the refine workflows they stage.
- Streaming work often crosses `stream`, `project`, `motion`, `pick`, `ctf`, and `nice`.
