---
name: simple-modern-fortran
description: Use when editing SIMPLE's Fortran code - SIMPLE's own rules beside the Fortran policy it shares with XEMA and mlx-fortran, including where small helpers already live (sorting, statistics, quoting, paths, file sizes, image arrays) and where named constants go, the parameters and command-line contract, generated sources, use-block and declaration layout, compile-time rules (allocatable heavy components, lean imports, no per-file flags), OpenMP team sizing, testers, and vectorisation.
---

# Modern Fortran In SIMPLE

Read `scripts/house/fortran_policy.md` first: the rules SIMPLE shares with XEMA and mlx-fortran (modules, exports,
names, lifecycle, optional arguments, forms not written, comments, OpenMP, compiler traps). This skill adds what is
SIMPLE's own, under the same headings, and each folder's guide (`simple-main-*`) adds its subsystem's rules.

## Files and modules

- Before writing a small helper (an ordering, a median, quoting, path or extension handling, a file
  size, a peak fit, an array teardown), find its owner in
  [references/library_owners.md](references/library_owners.md). Missing capability: extend the owner;
  never a contained or private copy.
- An older module that is a public record passed to free procedures (`simple_sigma2_state`) is no precedent for
  a new one. A new class is named after its module: `simple_<x>` holds `<x>`.
- Generated at build time, never edited by hand: `simple_args.f90` (the accepted
  keys, from the declarations in `simple_parameters.f90`, by
  `scripts/simple_args_generator.pl`), `simple_ui_default_values.f90`
  (`scripts/default_audit.py`) and the git hash (`scripts/insert_git_commit_hash.pl`).
- Release 4 keeps no backwards compatibility: no aliases, shims or old-format
  readers. The one exception is reading `.simple` project files of earlier
  releases.

## Names

- A workflow's tunables and file names go in a per-domain
  `src/defs/simple_defs_<domain>.f90` (`simple_defs_center`, `simple_defs_solve3D`,
  `simple_defs_stream_commanders`), imported with `only:`; commanders keep only logic tables (forwarded
  keys, stage orders, array capacities) and procedure-local values. Never add a workflow constant to a
  defs module `simple_core_module_api` re-exports (`simple_defs`, `_fname`, `_conv`, `_stream`): a change
  there recompiles every importer. A name in `src/defs`, `src/main/stream` or the params files must be
  unique across them: `scripts/default_audit.py` resolves UI defaults from one global table, last
  definition winning. Prefix generic names with the workflow (`PYRAMID_`, `MASTER_`).

## Layout

- Continue a long import list on the next line at statement indent + 4 with `&`. Indentation is skill
  `simple-fortran-style`.
- Some legacy routines use `goto` (`simple_opt_lbfgsb.f90`) or macro calls continued over lines. Restructure
  instead of copying them; a continued macro call can leave continuation markers in the message it prints.

## Comments

- Long comments have been found to rot: `doc/refactoring_notes/completed/comment_novel_inventory_2026-09-30.md`.
- Never call continuous pose refinement "polish"/"polishing" (names, comments,
  help, docs): in cryo-EM polishing is per-particle motion correction. Say
  continuous refinement, or continuous follow-up for the `pose_cont=yes` pass.

## OpenMP

- Size per-thread work arrays by `omp_get_max_threads()`, not by `nthr_glob` or `params%nthr`.
- The fast gate runs at one thread, with teams capped at 4, so a tester forces its team. Stress new parallel
  code by hand at the machine's full thread count, repeated, bit for bit where the result is deterministic.

## Traps of the compiler

- Do not rely on integer overflow (wrap-around hashes or random generators): it
  is undefined and the Release build is `-O3`. Use 64-bit integers and explicit
  `modulo`.

## Parameters and command lines

- In commanders, normalize and validate `cmdline` before the single `params%new(cline)` call; never construct a `parameters` object twice in one commander execution path.
- After `params%new(cline)` or a builder parameter initializer, treat the typed
  `parameters` object as authoritative. Use `params%...` fields in workflow
  logic instead of re-reading parsed values with `cmdline%get_iarg`,
  `get_rarg`, or `get_carg`.
- New SIMPLE command-line arguments must be represented in
  `src/main/params/simple_parameters.f90` and registered through the normal
  parsing/checking path before downstream code consumes them.
- For project-file workflows, do not pass native `box`/`smpd` through child
  command lines. Project metadata is the native sampling authority; pass
  `box_crop` only when a deliberate crop is requested and let parsing derive
  `smpd_crop`.
- Keep child command lines sparse. Set only values that change behavior or
  preserve execution mode rather than restating defaults already supplied by the
  child commander or `parameters`.
- Shell commands built for `exec_cmdline`/`execute_command_line` quote every path with `posix_quote`.
  Remove directory trees with `simple_rmdir`, never `rm -rf`.

## Compile Time

The rule set is `doc/policies/compile_time_policy.md`. gfortran expands the
initialization, copy and clean-up of every plain (non-allocatable) component tree
inline, at each declaration and assignment, so large inline types cost compile time
everywhere they are declared.

- A component of a large type (`parameters`, `cmdline`, a stream stage, `ptcl_sieve`,
  any aggregate with many allocatable or string fields) is `allocatable`. Allocate
  it right before its constructor (`if( .not. allocated(self%x) ) allocate(self%x)`)
  and deallocate it in `kill` on every path, including the early return of a
  `kill` that checks `l_exists`.
- Never store a copy of a whole `parameters` (`self%params = params`). Copy the
  fields the object reads; delete a copy nothing reads.
- In testers, a local stage, sieve or similar object is
  `class(T), allocatable :: x` followed by `allocate(x)`; helper dummies are
  `class(T)`.
- Module variables used only by one submodule are declared in that submodule;
  state shared by several submodules goes into a small companion module the parent
  imports (`simple_nu_filter_vars`), not into the parent.
- Module-level `use` lines are build-order edges for every importer: import with
  `only:` and only what the module itself needs; put procedure-only imports in the
  procedure or its submodule. Do not add umbrella modules or re-exports.
- With a third-party module, name the entities you use (`use json_module, only: json_core, json_value`).
- Fix warnings in code; SIMPLE-owned sources take no per-file compile options and
  no new CMake targets.

## Testers

- Writing or editing a test: [references/testing.md](references/testing.md), the policy's rules in short.
- A tester (`simple_<x>_tester.f90`, entry `run_all_<x>_tests`) runs only from a
  suite table in `src/main/commanders/test/simple_commanders_test_class.f90`
  (`add_suite`). Nothing reports a tester that no table calls; the fast gate's
  `scripts/simple_check.py test_registry` checks only that the tables, the test UI's
  `suite=` help, the routers and CTest agree. Rules:
  `doc/policies/test_environment_policy.md`.
- No entity is public only for its tester: a tester that needs private entities
  is a submodule of the module it tests, and fixtures several tests share are
  `simple_test_<x>_fixture` modules in `src/main/commanders/test/` (policy 4.3).

## Vectorisation

The Release build has no fast maths, so gfortran needs help to vectorise a hot loop:

- Avoid `min`/`max` (their NaN branches), `nint` and arithmetic inside `merge`'s arms in the loop.
- Put a loop over complex arrays in a routine with explicit-shape dummies; over local arrays it stayed scalar.
- Under `-fPIC` a public module procedure is not inlined into a loop, even in its own module; a private
  body may be, but is not always. Check the object (`nm`, `objdump -d`) before claiming a call is gone.
- Float32 partial sums added in double pay where a kernel is arithmetic-bound and its consumer tolerates
  last-bit noise, not where an optimiser was tuned for a double cost
  (`doc/implementation_notes/completed/float32_kernels_and_pcg_precond_report.md`).
- A float32 pass that normalises by float32-rounded scale factors carries a coherent relative error of up to a
  few 1e-8; correct its sums in double for the exact scale ratio when a tangential or ill-conditioned matrix
  follows. Any precision change: `doc/policies/precision_validation_policy.md`.
- `params%new` reseeds the process: a test fixture built by it takes its seed afterwards.

## Debugging And Build Notes

- Debug build: `./compile_debug.sh` (runtime checks including bounds; `--traps`
  for floating-point traps); `./compile_clean.sh` for Release. Both run the
  fast gate unless `--exclude-tests`.
- Helpful notes: `doc/how2s/how2debug_fortran.md`
- Many objects expose derived-type state through type-bound methods; prefer following those paths before adding temporary print code.
