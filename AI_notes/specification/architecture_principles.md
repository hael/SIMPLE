# Architecture principles: the house rules of SIMPLE, XEMA and mlx-fortran, seen from SIMPLE

The register of the rules the three repositories share. Most began in SIMPLE; XEMA adopted SIMPLE's architecture item
by item, added rules and checked them with scripts, and mlx-fortran took from both. On 2026-12-17 the maintainer
decided that the three keep one set of rules wherever their work allows it. This page says, for SIMPLE, where each rule
came from and why it holds here. The other two have the same page, with the same sections:
`AI_notes/specification/architecture_principles.md` in mlx-fortran and `AI_notes/specification/architecture_principles.md` in XEMA.

Each item is **own** (it began in SIMPLE), **adopt** (taken as it is), **adapt** (changed, with the reason) or
**reject** (with the reason); section 10 lists what is **open**. The binding text is in `AGENTS.md`,
`scripts/house/fortran_policy.md`, the policies and the skills. If this page and one of them disagree, that is a defect
to fix first. A decision recorded here carries its date; a rule without one is older than this page.

## 1. What kind of code this is

SIMPLE is an application platform: about 900 compiled sources, many programs, distributed and streaming execution, a
project file that outlives a run, and a user interface generated from its metadata. Three differences from the other two
follow from that and are kept on purpose:

- **Commanders instead of typed requests.** A SIMPLE command runs as `ui -> exec -> commander -> strategy/domain
  object` on a `(params, build)` pair (`AI_notes/policies/layering_and_project_ownership_policy.md`). XEMA turns its command
  line into one typed request per command. Taking that over is planned, not decided:
  `AI_notes/notes/planned/next_release/x_execution_layer_adoption.md`.
- **One parameters object.** `parameters` is built once per commander and is authoritative from then on. XEMA keeps the
  built-once rule with typed configuration.
- **The rules of a C binding** (handles, status checks, a public interface with a compatibility promise, at most five
  arguments) are mlx-fortran's alone. SIMPLE's GPU code follows `AI_notes/policies/mlx_backend_policy.md`.

## 2. Modules, types and lifecycle

The rules are `scripts/house/fortran_policy.md`, the same file in the three repositories (2026-12-17).

- **Own: naming and headers.** File name equals module name, one module or submodule per file, the `!@descr:` line from
  which the code map is generated, `<folder>.inf`.
- **Own: lifecycle.** `new` and `kill` in symmetry, encapsulated classes, large types split into submodules, large
  components allocatable (the reason is compile time: `AI_notes/policies/compile_time_policy.md`).
- **Own: optional arguments come last**, and an argument is optional only if some calls omit it.
- **Adopt (XEMA, mlx-fortran; 2026-12-17): a library module lists its exports** in one `public ::` block followed by a
  bare `private`. Modules of constants export all they hold. XEMA gave up its own rule, visibility by majority, for this
  one.
- **Adopt (2026-12-17): import tiers.** Six tiers, bottom to top; a module imports from its own or a lower one. The
  folders of each tier and the imports still frozen are in `scripts/house_profile.py`.
- **Adopt (XEMA): the forms not written.** `goto` and numbered labels, `block`, module-level operator interfaces.
- **Adopt (XEMA; 2026-12-17): comments use `!`, without Doxygen markup.** The existing ones changed on that date:
  the markers `!>`, `!<` and `!!` and the commands `\brief`, `\param` and `@p` went, since nothing builds Doxygen
  pages. The wording and every object file stayed the same.
- **Own: a comment cites no document.** Checked in all three since 2026-12-17.
- **Own: constants in CAPITALS**, in practice: about 3 % of SIMPLE's are not. Written down on 2026-12-17.

## 3. Writing Fortran

- **Own: the declaration layout**, `scripts/house/declaration_layout.md`. Since 2026-12-17 it is the layout of all
  three, written by one formatter and held by the shared check `decl_layout`.
- **Own: no macro call continued over lines**, no guard and access in one expression, no reliance on integer overflow.

## 4. Parallelism

- **Own: the OpenMP form.** `default(shared)` with explicit `private`, explicit `schedule`, `proc_bind(close)`.
- **Own: a parallel path is tested on a forced team** against the serial result.
- **Own, adopted by the other two: a scalar `type(T), allocatable` written in a region loses the writes**
  (`omp_allocatable`), found in the first GPU run on 2026-12-08.

## 5. Errors

- **Own: the mechanism.** One error module and two macros that carry file and line. XEMA tells programming faults from
  scientific outcomes, which it records and does not stop on; SIMPLE stops.

## 6. Building

- **Own: GNU Fortran only, with a version floor; the compiler found before `project()`; one library target; sources
  globbed; thin compile scripts; a pinned OpenBLAS.** `AI_notes/policies/compile_time_policy.md`, `AI_notes/policies/blas_policy.md`.
- **Own: no compile options per file** and no new optimization flag without a run-time benchmark.
- **Own: Python for the build is the standard library, 3.7 or newer.**

## 7. Tests

- **Own: one test executable**, area suites as CTest entries, assertions that reach the exit status, expected values from
  outside the code under test (`AI_notes/policies/test_environment_policy.md`).
- **Adopt (XEMA): the number of test processes is budgeted**; configuration fails when the count differs.
- **Adopt (XEMA; 2026-12-17): a check that comes with a fix is shown to fail without it.**

## 8. The static gate

- **Adopt (XEMA; 2026-12-17): `scripts/check_tree.sh`**, every check that needs no compiler, run first by every build
  script and by `.github/workflows/static_gate.yml` on every push, and the same in the three repositories.
- **Own: `scripts/house/`** (2026-12-17). The checks the three share are one folder, byte for byte, with the master copy
  here. What differs is in `scripts/house_profile.py`; findings a rule still allows are in `scripts/house_ledger.txt`.
- **Adopt (XEMA): ledgers may only shrink**, and a new rule that reading can check comes with its check.

## 9. Documentation and records

- **Adapt (XEMA, mlx-fortran): this register** (2026-12-17). Theirs record what they took from SIMPLE; this one records
  what the three share and what SIMPLE took back.
- **Own: policies state today's contract** (`AI_notes/policies/README.md`); plans lie in `planned/`, `completed/` and
  `rejected/`; a plan for an agent follows `AI_notes/guides/how2write_agent_plans.md`, which mlx-fortran uses too.
- **Reject (XEMA, mlx-fortran): a history file per month.** In SIMPLE the notes under `completed/` and `rejected/` and the
  Git log keep that record, and a second one would repeat them.
- **Adopt (XEMA, owner 2026-12-17): two areas by reader, one layout in the three.** `AI_notes/` is the record of the
  agents and the maintainer (`policies/`, `specification/`, `notes/` with `planned/`, `completed/` and `rejected/`,
  `guides/`, and `history/` in XEMA and mlx-fortran); `docs/` holds the pages for people, without dates, status or
  paths into the record. The layout and the writing rules are `scripts/house/documentation_policy.md`; `doc_layout`
  and `human_docs` hold them, the second from XEMA's `check_human_docs.py` with mlx-fortran's labels (plan numbers,
  note names) added. Adapted: XEMA's `plan/`, `design_notes/`, `ideas/` and `reports/` were too fine and fold into
  `notes/`; SIMPLE's implementation and refactoring notes merge there too, and `doc/` is gone. A how-to goes by its
  reader: the ones a person follows are in `docs/guides/`, those on how agents work in `AI_notes/guides/`. Rejected:
  a separate folder per kind of note (the status is the folder; the kind is the note's own business).
- **Adopt (2026-12-17): one instruction file.** `AGENTS.md` holds the instructions; `CLAUDE.md` and
  `.github/copilot-instructions.md` point to it. Before, five files repeated the same rules in different words. The
  headings and the shared passages are the same in the three repositories (`instructions`).

## 10. Agent workflow

- **Own: an agent builds and tests its own work** and reports what ran.
- **Own: Git is read-only unless the maintainer asks for a commit**, and an agent never pushes. Since 2026-12-17 the
  wording is the same in all three; XEMA allowed no commits before.
- **Own: whether a feature sits behind a key is decided case by case.** XEMA put every feature behind a key, off by
  default, until 2026-12-17.
- **Adopt (XEMA; 2026-12-17): a second code path needs a gain above 30 %.** Two implementations of one computation are
  two sets of proofs, and they drift apart.
- **Own: dead code is deleted, and the compiler proves it dead** (skill `simple-dead-code`).

## 11. What is still open

Rules that XEMA and mlx-fortran hold and SIMPLE does not. None is decided for SIMPLE; each would touch much code.

| Rule | What it would mean here |
|---|---|
| Reals are never compared with `==` or `/=` | a helper for bit identity, `-Wcompare-reals`, and a ledger |
| Optional arguments are passed by keyword | a check, and a ledger of the calls that do not |
| A family of codes is one derived-type constant with a component per code | new families only, or a change in `src/defs` |
| A type that owns what Fortran does not release has a finalizer | an audit of pointer components, C memory and units |
| No mutable state at module level | the remaining globals and companion modules removed |
| Zero warnings is enforced in CI | a build with warnings as errors |
