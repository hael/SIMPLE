# Declaration layout

The one layout of declarations, imports and trailing comments in SIMPLE, XEMA and mlx-fortran. `align_fortran_decls.py`
in this folder writes it, and the check `decl_layout` holds every source to it:

```sh
python3 scripts/house/align_fortran_decls.py FILE ...     # rewrite; --check only reports; no file: the whole tree
python3 scripts/house/check.py decl_layout
```

The formatter keeps the order of declarations and attributes, every token, literal and comment, and the preprocessor
lines. Rule, formatter and its tests (`scripts/tests/test_align_fortran_decls.py` in SIMPLE) change together.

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
- Adjacent `use ..., only:` statements share one `only:` column, intrinsic modules and `!$ use` among them.
- Of several blank lines one stays.
- Type-bound bindings, statements with semicolons and tab-indented declarations
  are outside declaration alignment.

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
    real(sp),          allocatable :: dists(:,:)       ! (nrefs, nptcls) the rows' distances
    integer,           allocatable :: inpls(:,:)       ! (nrefs, nptcls) the drawn in-plane indices
    ! the sizes
    integer                        :: nptcls = 0       ! particles
    logical                        :: exists = .false. ! made
    integer                        :: nrefs = 0, nstates = 0
    type(c_ptr)                    :: plan_of_the_batch(NPLANS) = c_null_ptr ! far longer: alone
end type fill_result
```

```fortran
character,        parameter :: TAB = achar(9)
character(len=*), parameter :: COLUMNS = 'frequency'//TAB//'masked'//TAB// &
    &'randomized'//TAB//'corrected'
real,             parameter :: FSC_TOL = 2.e-6 ! beside a continued declaration: its columns
type :: half_job
    real           :: prior_min  = 0., prior_max = 0.
    integer(int64) :: digest     = 0_int64 ! between two of several entities: their = column
    logical        :: l_ml_solve = .false., ready = .false.
end type half_job
```
