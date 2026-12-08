---
name: simple-fortran-style
description: Use when writing or editing SIMPLE Fortran (.f90) and before handing it off, and when asked to tidy, format or align code. Covers the declaration-block layout rule of procedures and derived types (dummy, attributed-local and plain-local tables, the intent column, `=` and trailing-comment alignment, declaration order) and the scripts/align_fortran_decls.py tool that applies and checks it library-wide.
---

# Fortran layout in SIMPLE

Layout is mechanical: a tool applies it, never hand-align. Run it on what you touched before
handing off; it changes whitespace and the order of declaration lines only, and is idempotent.

```
python3 scripts/align_fortran_decls.py <file.f90> ...     # rewrite
python3 scripts/align_fortran_decls.py --check            # whole library: list files that differ, exit 1
```

No file argument means every tracked `.f90` outside `src/extlibs/`. The tool refuses a rewrite
that changes any other text. Standard library only, so the Python floor of `CLAUDE.md` holds.

## The rule: procedures, programs, interface bodies

A **section** is a run of adjacent declaration lines at one indent; a blank line, a comment, a
preprocessor line or any other statement ends it. Its lines are ordered **dummies, attributed
locals, plain locals**, each group in its original order, and each group is a table whose columns
pad to the widest cell:

- **Dummies** (an `intent(...)`): `type[, other attributes],` | `intent(...)` | `::`. `optional`,
  `allocatable`, `pointer` stay with the type, so the `intent` column lines up. A `procedure(...)`
  dummy sits in the table with no intent cell.
- **Attributed locals** (`allocatable`, `pointer`, `parameter`, ...): `type,` | attributes | `::`.
  Always their own table, never folded into the plain one.
- **Plain locals**: `type` | `::`.
- After `::`, single-entity initializers align their `=` / `=>` within the table; a trailing
  comment goes one space after the widest code line that has one.
- A continued declaration (`&`) moves and aligns by its first line and keeps its continuation
  lines. The tool leaves a section in its order when moving a line would put a name before the
  declaration it uses.

```fortran
        class(cmdline),    intent(inout) :: cline_here
        integer,           intent(in)    :: iter_here
        logical, optional, intent(in)    :: l_carry
        type(sp_project), allocatable :: spproj !< read after every switch
        type(string),     allocatable :: seed_vols(:)
        type(cmdline) :: cline_rec, cline_sigma
        real          :: smpd
```

## Derived types

Components (before `contains`) are one table per run of adjacent lines: `type[, attributes]` |
`::`, with `=` and comments aligned as above. Components are never reordered: their order is
the layout.

## Not touched

Module-level variables, type-bound `procedure`/`generic`/`final` lines, `use` lines (align
`only:` as `simple-modern-fortran` says) and anything in a file under `src/extlibs/`.

## Writing code that stays tidy

- Write dummies first, then locals; the tool sorts the rest, but a comment or blank line inside
  a block splits the section and the tables, so keep a procedure's declarations contiguous.
- No tabs in indents and no `;` between statements: the tool skips such lines.
- After a generated or bulk edit, rerun `--check` and fix by running the tool, not by hand; the
  fast gate fails on a file the tool would change.
- A library-wide pass is its own commit (style only), built and run through the fast gate, as the
  2026-11-24 pass was.

## Extending the tool

The rule lives in `scripts/align_fortran_decls.py` (module docstring, `Decl`, `format_table`,
`reorder`), on the shared helpers of `scripts/fsrc.py`. The fast gate runs it as the `decl_layout`
check (`python3 scripts/simple_check.py decl_layout`), which lists the files the tool would change.
A rule change means changing the tool, rerunning it over the library and updating this file
together; never leave the tool and the code disagreeing.
