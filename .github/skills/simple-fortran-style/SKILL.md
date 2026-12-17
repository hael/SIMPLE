---
name: simple-fortran-style
description: Use when writing or formatting SIMPLE Fortran declarations. Covers source order, local alignment of intent and ::, trailing comments, and the declaration formatter and its checks.
---

# Fortran declaration layout in SIMPLE

Keep declaration order meaningful to the reader. In an interface, declare arguments in
signature order where their dependencies allow it. In a procedure, keep related locals
together and put a group comment immediately above the declarations it describes.
The formatter preserves declaration and attribute order, literals, preprocessor lines
and comments. It leaves one blank line where it finds several.

Start module-level imports, declarations, and `interface` blocks in column one.
Indent type components and procedure signatures inside an interface by four spaces.
Indent the procedure's imports, argument declarations and continued signature lines
by a further four spaces. Contained procedures and each level of their executable
blocks use four spaces. Align a procedure's `contains` and `end` with its opening
statement. In a derived type, indent `contains` by two spaces and its bindings by four.

## Alignment

`scripts/house/declaration_layout.md` has the columns of declarations, imports and trailing comments, with
examples: SIMPLE, XEMA and mlx-fortran share them. No module variable stands among a module's constants: a
module holds its named constants in one block, and state belongs to an object or is passed as an argument.

## Format and check

Pass the files being edited to the formatter. Its standard-library mode writes the shared
layout. Add `--indent` for the full structural
format with findent 4.4.3 on PATH. This also indents continued imports and signatures
one level and retains hanging alignment in expressions. Keep the original indentation
inside continued character literals because CPP can include it in a macro argument's
string value. Check mode reports differences
with exit status 1. Without paths it visits every source outside `src/extlibs/`.

```sh
python3 scripts/house/align_fortran_decls.py --indent src/defs/simple_fftw3.f90
python3 scripts/house/align_fortran_decls.py --indent --check
python3 scripts/simple_check.py decl_layout
python3 -m unittest discover -s scripts/tests -p test_align_fortran_decls.py
```

The repository-wide `decl_layout` gate applies the same strict declaration, import
and trailing-comment rules as the formatter.

Keep the [rule](../../../scripts/house/declaration_layout.md), its [implementation](../../../scripts/house/align_fortran_decls.py), and the
[regression fixtures](../../../scripts/tests/test_align_fortran_decls.py) together when
changing layout, then stamp and copy the folder (skill `simple-architecture`). The fast gate runs the fixtures and the repository layout check.
