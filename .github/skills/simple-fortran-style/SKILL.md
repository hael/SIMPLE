---
name: simple-fortran-style
description: Use when writing or editing SIMPLE Fortran (.f90) and before handing it off, and when asked to tidy, format or align code. Covers the declaration-block layout rule of procedures (type, attribute and `::` columns, `=` and trailing-comment alignment) and the scripts/align_fortran_decls.py tool that applies and checks it library-wide.
---

# Fortran layout in SIMPLE

Layout is mechanical: a tool applies it, never hand-align. Run it on what you touched before
handing off; it changes whitespace only and is idempotent.

```
python3 scripts/align_fortran_decls.py <file.f90> ...     # rewrite
python3 scripts/align_fortran_decls.py --check            # whole library: list files that differ, exit 1
```

No file argument means every tracked `.f90` outside `src/extlibs/`. The tool refuses a rewrite that
changes anything but whitespace. Standard library only, so the Python floor of `CLAUDE.md` holds.

## The rule

In a procedure, program or interface body, each **run** of adjacent declaration lines at one indent
is a table. A run ends at a blank line, a comment, a preprocessor line, any other statement, an
indent change, or a line of the other kind below.

- **Attributed run** (every line has an attribute: `intent`, `allocatable`, `parameter`, `optional`,
  `pointer`, ...): `type,` | attributes | `::`, each column padded to its widest cell. Dummies,
  parameters and allocatable locals that sit together are one table.
- **Plain run** (no attribute): `type` | `::`, padded to the widest type.
- After `::`: single-entity initializers align their `=` / `=>` within the run (one space each
  side); a trailing comment goes one space after the widest code line that has one.
- A continued declaration (`&`) joins the run through its first line; its continuation lines stay.

```fortran
        type(string), intent(in)  :: dir
        integer,      intent(in)  :: state, box
        real,         parameter   :: TOL = 2.e-6
        class(image), allocatable :: e, o, m
        type(string)      :: fe, fo
        character(len=64) :: onset_text
        integer           :: onset, k
```

Not touched, align them by the neighbouring code: derived-type components, module-level
variables, type-bound `procedure`/`generic`/`final` lines, procedure-pointer declarations,
`use` lines (alignment of `only:` is in `simple-modern-fortran`).

## Writing code that stays tidy

- Group declarations so a run means something: dummies, then parameters, then locals. Put
  attribute-less locals together in one plain run rather than interleaving them with allocatables.
- Do not insert a comment or blank line inside a declaration block to separate one name; that
  splits the table.
- Do not mix tabs into indents or put two statements on a line (`;`): the tool skips such lines.
- After a generated or bulk edit, rerun `--check` and fix by running the tool, not by hand.
- A library-wide pass is its own commit (style only), built and run through the fast gate in
  normal and reverse order, as the 2026-11-24 pass was.

## Extending the tool

The rule lives in `scripts/align_fortran_decls.py` (module docstring and `format_run`). A rule
change means changing the tool, rerunning it over the library and updating this file together;
never leave the tool and the code disagreeing. Not in the fast gate yet: adding
`"$PY" "$ROOT/scripts/align_fortran_decls.py" --check` to `scripts/run_fast_gate.sh` is the way
to enforce it.
