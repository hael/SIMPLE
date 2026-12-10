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

## Local alignment

- Adjacent declarations in a module, procedure or interface at the same indent
  share columns while their layouts match.
  Lines with `intent(...)` align `intent` and `::`; the attributes before `intent`
  take a column of their own, and the types of the lines that have them share one.
  A `procedure(...)` line without attributes can join this run. Declarations with
  other attributes align the type, attributes and `::`. Plain declarations align `::`.
  Each change of layout starts a new run in place. A blank line or other statement
  ends the run, and in a procedure or interface a standalone comment does too.
- For new dummy declarations, write `optional`, `allocatable` or `pointer` before
  `intent(...)`. The formatter accepts the existing attribute order on each line.
- Within a derived type, components align their type, their attributes and one `::`
  column. A standalone comment between components does not end their run, nor one
  between a module's declarations (its constants under their group comments); a blank
  line does.
- Single-entity initializers of adjacent declarations align their `=` or `=>`. A
  declaration without one, or of several entities, ends the group: a long name pads
  its neighbours, not the whole type. A declaration of several entities keeps its
  text as typed. One single-entity initializer between two declarations of several
  entities takes the column their first `=` share, when its name fits there.
- Trailing comments of neighbouring declarations in a run share one column, the
  shorter declarations padded to it. A declaration more than 12 columns longer
  (`COMMENT_SPREAD`) may keep its comment one space after its code, and a stretch of
  the run may take a column of its own. The formatter takes the cheapest layout: a
  space of padding costs 1, a comment left alone 48 (`COMMENT_ALONE`), a column 96
  (`COMMENT_BREAK`). So one long declaration does not move a table, a few short ones
  do not break it, and ten of them beside a wider stretch keep their own column.
  A comment on an executable statement or a continuation line stays one space after
  the code.
- A continued declaration shares its neighbours' type, attribute and `::` columns. It
  sets no `=` or comment column. Its continuation lines that hang under its entities
  move with its `::`; one at the plain continuation indent, or inside a character
  literal, stays.
- No module variable among a module's constants: a module holds its named constants
  in one block, and state belongs to an object or is passed as an argument.
- Type-bound bindings, statements with semicolons and tab-indented declarations
  are outside declaration alignment. For `use ..., only:` see
  [simple-modern-fortran](../simple-modern-fortran/SKILL.md).

```fortran
        class(cmdline),             intent(inout) :: cline
        integer,                    intent(in)    :: iter
        logical,          optional, intent(in)    :: carry
        character(len=*), optional, intent(in)    :: fsc_mask
        ! CTF kernel scalars (precomputed)
        real    :: sum_df, diff_df
        integer :: shell
        character(len=:), allocatable :: msg
```

```fortran
type :: fill_result
    class(parameters), allocatable :: params
    real(sp),          allocatable :: dists(:,:)       !< (nrefs, nptcls) the rows' distances
    integer,           allocatable :: inpls(:,:)       !< (nrefs, nptcls) the drawn in-plane indices
    ! the sizes
    integer                        :: nptcls = 0       !< particles
    logical                        :: exists = .false. !< made
    integer                        :: nrefs = 0, nstates = 0
    type(c_ptr)                    :: plan_of_the_batch(NPLANS) = c_null_ptr !< far longer: alone
end type fill_result
```

```fortran
character,        parameter :: TAB = achar(9)
character(len=*), parameter :: COLUMNS = 'frequency'//TAB//'masked'//TAB// &
    &'randomized'//TAB//'corrected'
real,             parameter :: FSC_TOL = 2.e-6 !< beside a continued declaration: its columns
type :: half_job
    real           :: prior_min  = 0., prior_max = 0.
    integer(int64) :: digest     = 0_int64 !< between two of several entities: their = column
    logical        :: l_ml_solve = .false., ready = .false.
end type half_job
```

## Format and check

Pass the files being edited to the formatter. Its standard-library mode aligns declaration
blocks and adjacent `use ..., only:` statements, an OpenMP-guarded `!$ use` among them
included. Add `--indent` for the full structural
format with findent 4.4.3 on PATH. This also indents continued imports and signatures
one level and retains hanging alignment in expressions. Keep the original indentation
inside continued character literals because CPP can include it in a macro argument's
string value. Check mode reports differences
with exit status 1. Without paths it visits tracked `.f90` files outside `src/extlibs/`.

```sh
python3 scripts/align_fortran_decls.py --indent src/defs/simple_fftw3.f90
python3 scripts/align_fortran_decls.py --indent --check
python3 scripts/simple_check.py decl_layout
python3 -m unittest discover -s scripts/tests -p test_align_fortran_decls.py
```

The repository-wide `decl_layout` gate applies the same strict declaration, import
and trailing-comment rules as the formatter.

Keep the rule, its [implementation](../../../scripts/align_fortran_decls.py), and the
[regression fixtures](../../../scripts/tests/test_align_fortran_decls.py) together when
changing layout. The fast gate runs the fixtures and the repository layout check.
