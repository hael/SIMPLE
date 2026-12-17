# Fortran policy of SIMPLE, XEMA and mlx-fortran

How Fortran is written in the three repositories. This file is the same in each; SIMPLE holds the master copy,
and an edit made elsewhere fails the static gate. What holds for one repository alone is in its modern-fortran
skill, which follows the headings of this page. Where the three differ on purpose, or have not yet settled a
rule, the table at the end says so.

A name in parentheses, like (`visibility`), is the check of `scripts/house/check.py` that enforces the rule. Code
older than a rule is counted in `scripts/house_ledger.txt`: the counts may only fall, so fix a file's findings
when you work in it and run `scripts/house/check.py --lower`.

## Files and modules

- One module or submodule per file, named like the file, with the repository's prefix. The first line is
  `!@descr: <one line>`, and a folder that holds Fortran has a one-line `<folder>.inf` (`descr`). The code map is
  generated from these lines.
- Stateful code is a class: private components, `new` and `kill`, its behaviour in type-bound procedures, and
  getters only for what other code reads. Its module exports the type and its constants, and no unrelated
  utility. Do not write it as a public record passed to free procedures.
- A type owns state or is a point of polymorphism; otherwise it is not a type. Procedures that need neither are
  module procedures named for what they act on.
- A large type is one parent module, with the type and the interfaces, and submodules grouped by concern. Extend
  the submodule that owns the concern rather than the parent.
- A module imports from its own tier or a lower one (`import_tiers`; `--table` prints the tiers).
- A helper has one owner. If two modules need the same routine, put it in a module both may import, never one
  importing the other's.

## Imports and exports

- Every import has an only-list (`use_only`), in test programs too, and `implicit none` stands in every module.
- Import a name from the module that declares it. An import that one procedure needs goes into that procedure or
  its submodule: an import at module level is a build-order edge for everything that imports the module.
- Do not add an aggregator module or a re-export without need; the table says what each repository has.
- A library module lists its exports in one `public ::` block followed by a bare `private`, and never writes
  `public` on a declaration (`visibility`). A module of constants and behaviourless types exports all it holds.
- A constant or a behaviourless record that another module needs is declared in `src/defs`; one that only its own
  module uses stays there. Move it when it is exported, not before.
- gfortran warns about no unused imported name: delete an import with the code that used it.

## Names

- Constants are written in CAPITALS, everything else in lower case.
- Fortran ignores case. A module cannot hold an entity of its own name, and a local variable or a dummy spelled
  like an imported constant hides it without a word: rename the constant on import, or name it so that no local
  can collide.

## Types and lifecycle

- A stateful type has `new` and `kill`; `kill` may be called twice. A value object has neither.
- A component of a large type is `allocatable`, allocated just before its constructor and released in `kill` on
  every path. As a plain component its whole tree is expanded at every declaration and assignment.
- A scalar `type(T), allocatable` that a parallel region writes loses the writes (gfortran 14 to 16): declare it
  `class(T), allocatable` (`omp_allocatable`).

## Procedures

- Required arguments come before optional ones (`optional_last`). An argument is `optional` only if some calls
  give it and some do not; if all do, make it required, and if none does, delete it with the code that reads it.
  Change all callers together.
- Fortran does not short-circuit `.and.` and `.or.`. Never put a guard and the access it protects into one
  expression (`allocated(a) .and. a(i) > 0`); nest the `if`s. Debug builds catch many of these, Release none.
- An impure function is not an operand of `.and.` or `.or.`: the compiler may skip the call.
- Parenthesize `.eqv.` and `.neqv.` where they meet `.and.` or `.or.`, which bind more tightly.

## Layout

- Not written: `block`, `goto` and numbered labels, Doxygen comments (`!>`, `!<`, `!!`, `\brief`, `@p`),
  module-level `interface operator` and `interface assignment` (operators are type-bound generics), a macro call
  continued over lines, and a typed character constructor whose first element is built at run time (`code_forms`).
- In a comment a name that reads as an ordinary word stands in backquotes: `` `phase` ``, but nparts_ctf.
- `if( cond )then` and `endif`; named ends for types and procedures.
- Declarations, imports and trailing comments have one layout, the columns of `declaration_layout.md`
  (`decl_layout`).
- The formatters write the layout, not the hand: `scripts/house/align_fortran_decls.py`, and the repository's own in
  the table. Run them on every file you touched before handover.

## Errors

- Errors go through the repository's one error module (the table names its calls). A macro call stays on one
  physical line, since a continuation inside it is flattened into invalid code; a long message goes through a
  named character variable.

## Comments

- A file header is the `!@descr:` line and at most five more. A procedure header has at most three lines, a
  comment inside a body one or two. A comment says why, or states an invariant, a unit or an owner that the code
  does not show. If it is harder to read than the code, delete it.
- A comment is self-contained (`comment_refs`): it cites no document, plan, policy, decision, section or phase. It
  holds no dates, names of people, commit hashes, measurements, history, rejected alternatives, `file.f90:NNN`
  references or paths outside the repository. The documents point at the code, not the code at them.
- A comment does not list what the compiler knows (dependencies, routines, fields). A switch or path it names exists.
- When code changes, correct or delete the comments it makes false. A new procedure goes above the header comment
  of the next one, never between the two.

## OpenMP

- `default(shared)` with explicit `private` lists, an explicit `schedule`, and `proc_bind(close)`.
- No string building, no allocatable character temporaries, no I/O and no call into a routine with buffers at module
  level inside a region: prepare names and messages before it. Work arrays, one per thread, are allocated before it and sized by the team that runs, read from
  `omp_get_max_threads()` just before the region.
- An error inside a region sets a status; raise it after the region.
- Every parallel path has a test that forces a team and compares with the serial result, bit for bit where the
  result is deterministic. A run on one thread shows nothing about thread safety.

## Traps of the compiler

All of this is legal Fortran that has cost one of the repositories time.

- A submodule that calls a private procedure whose body is in its module does not link with gfortran before 16
  (`submodule_linkage`); with gfortran 15 on Linux that holds for a separate module procedure too. Put a helper that
  one submodule needs into that submodule; one that the module and a submodule share is public, type-bound, or a
  separate module procedure whose body is in the submodule.
- The pointer result of a polymorphic type-bound function, passed straight on as an argument, corrupted a tree with
  gfortran 15.2: assign it to a local pointer first.
- A deferred-length character is sized by assignment (`s = repeat(' ', n)`), never by `allocate` after it was
  assigned.
- A declaration with an initial value implies `SAVE`: never initialize a local that must start afresh.
- `-128_int8` is a range error: write `int(-128, int8)`.
- `associate` over an element of a parameter array of a derived type, under an index known at run time, is
  rejected: copy the element into a local.
- An internal `read` cannot take a function result as its unit.
- A component section of an array of records (`links(1:n)%score`), passed to an array dummy, is a silent copy in and
  out: pass the array of records.
- Never pass a component beside its own object where either may be written. If the object is `intent(out)`, its
  default initialization erases the component before it is read.
- A typed array constructor inside an untyped one loses its type with gfortran 15 and earlier when an element's
  length is known only at run time: build one flat typed array.
- Assigning over an allocated polymorphic variable whose type has no components asks for zero bytes, which returns
  null on Linux: deallocate it first.
- A section of a component that is a deferred-length character array, passed to an assumed-length array dummy,
  arrived as the first element with gfortran 16.2 in Release: copy the element into a local array and pass that.
- With OpenMP on, every local is on the stack: an intrinsic such as `reshape` with a constant shape of tens of MB
  crashes. Give the shape at run time.

## Where the three differ

| Subject | SIMPLE | XEMA | mlx-fortran |
|---|---|---|---|
| Module prefix | `simple_` | `xema_` | `mlxf_`; public names `mlx_` |
| Formatters besides the shared one | none | `restyle_fortran.py`, which runs it, and `format_use_blocks.py` | as XEMA |
| Aggregator modules | the existing ones of `src/main/apis`, no new ones | one per layer, when a preamble repeats | `mlxf` alone, for users |
| Error calls | macros `THROW_HARD`, `THROW_WARN` | macros `THROW_HARD`, `THROW_WARN` | procedure `mlxf_fail` |
| Arguments per procedure | no limit | no limit | at most five |
| State at module level | companion modules of submodules; globals are being removed | none | a listed few |
| Finalizers | no rule | on types that own what Fortran does not release | on every type that owns a handle |
| `==` on reals | no rule | never | never |
| Optional arguments by keyword | no rule | always | always |
| Families of codes | no rule | one derived-type constant, plural, a component per code | as XEMA |
| Allocation inside a parallel region | no strings; arrays before it where possible | none | none |
| Integer overflow | never relied on | its FNV-1a hash relies on wrap-around | no case |
| Zero warnings | fixed in code, not enforced | enforced by review, `XEMA_WERROR` for CI | enforced in CI, `MLXF_WERROR` |
