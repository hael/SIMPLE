"""Regression fixtures for SIMPLE's declaration formatter."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from textwrap import dedent
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from house import align_fortran_decls as formatter
from house.fsrc import statement_ranges
from house.checks import decl_layout
from house.check import Context


CONTINUATION = """\
subroutine count_entries(n)
  implicit none
  integer, intent(out) :: n
  integer :: scratch
  integer, parameter:: total = 1 + &
      ! Two further entries.

      & 2
  scratch = total
  n = scratch
end subroutine
"""


class DeclarationLayoutTests(unittest.TestCase):
    def assert_layout(self, source, expected):
        expected = dedent(expected)
        actual = formatter.reformat(dedent(source))
        self.assertEqual(actual, expected)
        self.assertEqual(formatter.reformat(actual), expected)

    def test_interface_keeps_value_and_intent_arguments_in_signature_order(self):
        self.assert_layout("""\
            interface
                subroutine plan(rank, n, data, flags) bind(C)
                    use iso_c_binding
                    integer(c_int),value::rank
                    integer(c_int),intent(in)::n(*)
                    real(c_double),intent(out)::data(*)
                    integer(c_int),value::flags
                end subroutine
            end interface
            """, """\
            interface
                subroutine plan(rank, n, data, flags) bind(C)
                    use iso_c_binding
                    integer(c_int), value :: rank
                    integer(c_int), intent(in)  :: n(*)
                    real(c_double), intent(out) :: data(*)
                    integer(c_int), value :: flags
                end subroutine
            end interface
            """)

    def test_ctf_comment_stays_with_its_scalars(self):
        self.assert_layout("""\
            subroutine plane()
              ! CTF kernel scalars (precomputed)
              real::sum_df, diff_df
              integer::shell
              character(len=:),allocatable::msg
            end subroutine
            """, """\
            subroutine plane()
              ! CTF kernel scalars (precomputed)
              real    :: sum_df, diff_df
              integer :: shell
              character(len=:), allocatable :: msg
            end subroutine
            """)

    def test_interleaved_comment_and_blank_line_in_continuation(self):
        self.assert_layout(CONTINUATION, CONTINUATION.replace('parameter::', 'parameter ::'))
        self.assertIn((4, 7), statement_ranges(CONTINUATION.splitlines()))

    def test_continued_literal_with_a_bang_and_an_escaped_quote(self):
        source = """\
            subroutine example()
              character(*),parameter::label = 'a  &
                  ! A comment between two pieces of the literal.
                  &b''s !  &
                  &end'
            end subroutine
            """
        self.assert_layout(source, source.replace('),parameter::', '), parameter :: '))
        self.assertEqual(statement_ranges(dedent(source).splitlines()), [(0, 0), (1, 4), (5, 5)])

    @unittest.skipUnless(shutil.which('gfortran'), 'gfortran is required for the compiler check')
    def test_continuation_compiles_before_and_after_formatting(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'fixture.f90'
            for text in (CONTINUATION, formatter.reformat(CONTINUATION)):
                path.write_text(text)
                result = subprocess.run(['gfortran', '-std=f2008', '-fsyntax-only', str(path)],
                                        cwd=tmp, stderr=subprocess.PIPE, universal_newlines=True)
                self.assertEqual(result.returncode, 0, result.stderr)

    def test_component_comments_share_a_column_with_near_neighbours_and_leave_strings_intact(self):
        self.assert_layout("""\
            type :: settings
              integer :: n=1                           ! entries
              character(32)::label='don''t  fold ! me' ! field label
              real,pointer::p=>null()                  ! optional field
            end type
            """, """\
            type :: settings
              integer       :: n     = 1                   ! entries
              character(32) :: label = 'don''t  fold ! me' ! field label
              real, pointer :: p     => null()             ! optional field
            end type
            """)

    def test_components_align_type_attributes_and_comments_across_a_group_comment(self):
        self.assert_layout("""\
            type :: bench
                class(parameters), allocatable :: params
                real, allocatable :: sigma2(:,:) !< noise power
                integer, allocatable :: irots(:) !< rotations
                ! the plans
                type(c_ptr) :: plan = c_null_ptr
                integer :: nspace = 0, nstates = 0 !< the sizes of the search space of this benchmark
                logical :: exists = .false. !< made

                integer :: other
            end type
            """, """\
            type :: bench
                class(parameters), allocatable :: params
                real,              allocatable :: sigma2(:,:)             !< noise power
                integer,           allocatable :: irots(:)                !< rotations
                ! the plans
                type(c_ptr)                    :: plan = c_null_ptr
                integer                        :: nspace = 0, nstates = 0 !< the sizes of the search space of this benchmark
                logical                        :: exists = .false.        !< made

                integer :: other
            end type
            """)

    def test_initializers_align_with_their_neighbours_only(self):
        self.assert_layout("""\
            type :: work
                type(c_ptr) :: half_p = c_null_ptr
                real, pointer :: half(:,:) => null()
                real, allocatable :: lw(:)
                real :: power = 0.
                integer :: iref = 0, iptcl = 0
                logical :: l_made = .false.
                real, allocatable :: a(:)
                integer :: n = 0
                integer :: nbuilds = 0
            end type
            """, """\
            type :: work
                type(c_ptr)       :: half_p    = c_null_ptr
                real, pointer     :: half(:,:) => null()
                real, allocatable :: lw(:)
                real              :: power = 0.
                integer           :: iref = 0, iptcl = 0
                logical           :: l_made = .false.
                real, allocatable :: a(:)
                integer           :: n       = 0
                integer           :: nbuilds = 0
            end type
            """)

    def test_short_declarations_join_the_comment_column_and_a_far_longer_one_keeps_its_own(self):
        self.assert_layout("""\
            type :: slot
                integer, allocatable :: pool(:) !< the row's references
                integer, allocatable :: rw_ref(:), rw_ri(:) !< the pool's references
                real, allocatable :: scr(:) !< the screen
                real, allocatable :: sm_times(:,:)
                type(c_ptr) :: plan_of_the_batched_transforms(NPLANS) = c_null_ptr !< far longer than the rest
                integer, allocatable :: locn(:) !< the references to refine
            end type
            """, """\
            type :: slot
                integer, allocatable :: pool(:)             !< the row's references
                integer, allocatable :: rw_ref(:), rw_ri(:) !< the pool's references
                real,    allocatable :: scr(:)              !< the screen
                real,    allocatable :: sm_times(:,:)
                type(c_ptr)          :: plan_of_the_batched_transforms(NPLANS) = c_null_ptr !< far longer than the rest
                integer, allocatable :: locn(:)             !< the references to refine
            end type
            """)

    def test_a_long_table_keeps_its_comment_column_beside_a_wider_one(self):
        self.assert_layout("""\
            type :: maps
                real, allocatable :: a(:) !< one
                real, allocatable :: b(:) !< two
                real, allocatable :: c(:) !< three
                real, allocatable :: d(:) !< four
                real, allocatable :: e(:) !< five
                real, allocatable :: f(:) !< six
                real, allocatable :: g(:) !< seven
                real, allocatable :: h(:) !< eight
                type(c_ptr) :: ghalf_p = c_null_ptr !< the half
                type(c_ptr) :: gout_p = c_null_ptr !< the output
                real, pointer :: ghalf(:,:,:) => null() !< its view
                real, allocatable :: lw(:) !< masses
                logical :: l_wj = .false. !< made
            end type
            """, """\
            type :: maps
                real, allocatable :: a(:) !< one
                real, allocatable :: b(:) !< two
                real, allocatable :: c(:) !< three
                real, allocatable :: d(:) !< four
                real, allocatable :: e(:) !< five
                real, allocatable :: f(:) !< six
                real, allocatable :: g(:) !< seven
                real, allocatable :: h(:) !< eight
                type(c_ptr)       :: ghalf_p      = c_null_ptr !< the half
                type(c_ptr)       :: gout_p       = c_null_ptr !< the output
                real, pointer     :: ghalf(:,:,:) => null()    !< its view
                real, allocatable :: lw(:)                     !< masses
                logical           :: l_wj = .false.            !< made
            end type
            """)

    def test_module_constants_align_across_a_group_comment_and_blank_lines_are_single(self):
        self.assert_layout("""\
            module defs
            implicit none
            ! what is sent
            integer, parameter :: SENT_REFS = 1, SENT_PTCLS = 2, NSENT = 2
            ! what is fetched
            integer, parameter :: NFETCHED = 2
            character(len=*), parameter :: SENT_NAMES(NSENT) = [character(len=9) :: 'refs', 'particles']
            character(len=*), parameter :: FETCHED_NAMES(NFETCHED) = [character(len=6) :: 'dense', 'screen']

            real :: other
            contains


            subroutine f()
              ! a comment ends a procedure's run
              integer :: n
              ! the names
              character(len=8) :: name
            end subroutine f
            end module defs
            """, """\
            module defs
            implicit none
            ! what is sent
            integer,          parameter :: SENT_REFS = 1, SENT_PTCLS = 2, NSENT = 2
            ! what is fetched
            integer,          parameter :: NFETCHED                = 2
            character(len=*), parameter :: SENT_NAMES(NSENT)       = [character(len=9) :: 'refs', 'particles']
            character(len=*), parameter :: FETCHED_NAMES(NFETCHED) = [character(len=6) :: 'dense', 'screen']

            real :: other
            contains

            subroutine f()
              ! a comment ends a procedure's run
              integer :: n
              ! the names
              character(len=8) :: name
            end subroutine f
            end module defs
            """)

    def test_guarded_import_joins_the_imports_and_a_continued_declaration_shares_its_neighbours_columns(self):
        self.assert_layout("""\
            module sample
            use a, only: x
            !$ use omp_lib, only: omp_get_wtime
            use longer_name, only: z
            integer, parameter :: N = 3 !< entries
            real, parameter :: TOL = 1.e-6 !< tolerance
            character(len=*), parameter :: NAMES(2) = [character(len=5) :: 'first',&
                &'other']
            integer, parameter :: M = 4
            end module
            """, """\
            module sample
            use a,           only: x
            !$ use omp_lib,  only: omp_get_wtime
            use longer_name, only: z
            integer,          parameter :: N   = 3     !< entries
            real,             parameter :: TOL = 1.e-6 !< tolerance
            character(len=*), parameter :: NAMES(2) = [character(len=5) :: 'first',&
                &'other']
            integer,          parameter :: M = 4
            end module
            """)

    def test_hanging_lines_of_a_continued_declaration_follow_its_entities(self):
        self.assert_layout("""\
            module tables
            real, parameter :: TOL = 1.e-6
            integer, parameter :: SIZES(4) = [1, 2, &
                                             &3, 4]
            character(len=*), parameter :: TEXT = 'first &
                                  &second'
            character(len=*), parameter :: NAMES(2) = [character(len=5) :: 'first', &
                &'other']
            end module
            """, """\
            module tables
            real,             parameter :: TOL = 1.e-6
            integer,          parameter :: SIZES(4) = [1, 2, &
                                                      &3, 4]
            character(len=*), parameter :: TEXT = 'first &
                                  &second'
            character(len=*), parameter :: NAMES(2) = [character(len=5) :: 'first', &
                &'other']
            end module
            """)

    def test_attributes_before_intent_take_a_column_of_their_own(self):
        self.assert_layout("""\
            subroutine report( state, mode, map_time, nu_time, mask, res, weights, keep )
                integer, intent(in) :: state
                character(len=*), intent(in) :: mode
                real(dp), intent(in) :: map_time
                real(dp), optional, intent(in) :: nu_time
                character(len=*), optional, intent(in) :: mask
                real, optional, intent(in) :: res
                real, allocatable, target, intent(inout) :: weights(:)
                logical, intent(in), optional :: keep
            end subroutine report
            """, """\
            subroutine report( state, mode, map_time, nu_time, mask, res, weights, keep )
                integer,                               intent(in)           :: state
                character(len=*),                      intent(in)           :: mode
                real(dp),                              intent(in)           :: map_time
                real(dp),         optional,            intent(in)           :: nu_time
                character(len=*), optional,            intent(in)           :: mask
                real,             optional,            intent(in)           :: res
                real,             allocatable, target, intent(inout)        :: weights(:)
                logical,                               intent(in), optional :: keep
            end subroutine report
            """)

    def test_one_attribute_row_among_dummies_keeps_its_type_unpadded(self):
        self.assert_layout("""\
            subroutine f( cline, iter, carry )
                class(cmdline), intent(inout) :: cline
                integer, intent(in) :: iter
                logical, optional, intent(in) :: carry
            end subroutine f
            """, """\
            subroutine f( cline, iter, carry )
                class(cmdline),    intent(inout) :: cline
                integer,           intent(in)    :: iter
                logical, optional, intent(in)    :: carry
            end subroutine f
            """)

    def test_a_lone_initializer_between_declarations_of_several_entities_takes_their_column(self):
        self.assert_layout("""\
            type :: job
                real :: prior_min         = 0.0, prior_max = 0.0
                real :: prior_l1          = 0.0, prior_rms = 0.0
                integer(int64) :: digest = 0_int64 !< the curve the prior took
                logical :: l_solve           = .false., ready = .false.
                logical :: l_nonzero = .false. !< nonzero initial guess
                logical :: l_atm = .false. !< the re-solve
                integer :: nraw = 0, niters = 0
                real :: power = 0.
                integer :: iref    = 0, iptcl = 0
                logical :: a_longer_name = .false.
                integer :: n      = 0, m = 0
            end type
            """, """\
            type :: job
                real           :: prior_min         = 0.0, prior_max = 0.0
                real           :: prior_l1          = 0.0, prior_rms = 0.0
                integer(int64) :: digest            = 0_int64 !< the curve the prior took
                logical        :: l_solve           = .false., ready = .false.
                logical        :: l_nonzero = .false.         !< nonzero initial guess
                logical        :: l_atm     = .false.         !< the re-solve
                integer        :: nraw = 0, niters = 0
                real           :: power = 0.
                integer        :: iref    = 0, iptcl = 0
                logical        :: a_longer_name = .false.
                integer        :: n      = 0, m = 0
            end type
            """)

    def test_a_comment_far_from_its_neighbours_keeps_one_space(self):
        self.assert_layout("""\
            subroutine f()
              integer :: n !< entries
              real :: a_much_longer_declaration_of_many_names, and_another_one !< the outlier
              integer :: m !< more entries
            end subroutine
            """, """\
            subroutine f()
              integer :: n !< entries
              real    :: a_much_longer_declaration_of_many_names, and_another_one !< the outlier
              integer :: m !< more entries
            end subroutine
            """)

    def test_attribute_order_directives_and_line_endings(self):
        source = ('subroutine example(x)\r\n#ifdef HAVE_X\r\n'
                  '  integer,intent(in),optional::x    ! argument\r\n'
                  '#endif\r\nend subroutine\r\n')
        expected = source.replace('integer,intent(in),optional::x    !',
                                  'integer, intent(in), optional :: x !')
        self.assert_layout(source, expected)

    def test_module_variables_align_in_place(self):
        self.assert_layout("""\
            module settings
            integer::n
            character(32)::label
            real,parameter::scale=2.
            end module
            """, """\
            module settings
            integer       :: n
            character(32) :: label
            real, parameter :: scale = 2.
            end module
            """)

    def test_inline_comment_gaps_on_code_and_continuations(self):
        source = ("#define ENABLED(x) x   != 0\n"
                  "call emit('a ! b &\n"
                  "  ! interleaved note\n"
                  "  &c''s  ! d')    ! keep  text\n"
                  "if (ready) call run()!run\n"
                  "!$omp parallel do\n")
        expected = source.replace("d')    !", "d') !").replace("run()!", "run() !")
        self.assert_layout(source, expected)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'comments.f90'
            path.write_text(source)
            self.assertEqual(formatter.main(['--quiet', str(path)]), 0)
            self.assertEqual(path.read_text(), expected)

    def test_multiline_macro_is_verbatim_even_inside_a_module(self):
        source = ("module sample\n"
                  "#define BINDINGS \\\n"
                  "  use long_name,only : x \\\n"
                  "  integer,parameter::n=4     ! expansion\n"
                  "integer::y\n"
                  "end module\n")
        self.assert_layout(source, source.replace('integer::y', 'integer :: y'))

    def test_gate_rejects_ragged_comments_and_accepts_a_shared_column(self):
        strict = 'subroutine f()\n  real :: x     ! first\n  real :: total ! sum\nend subroutine\n'
        legacy = strict.replace('x     !', 'x !')
        self.assert_layout(legacy, strict)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            path = Path(tmp) / 'sample.f90'
            ctx = Context(tmp, False, [])
            with patch.object(Context, 'sources', return_value=[path.name]):
                for source, status in ((legacy, 1), (strict, 0)):
                    path.write_text(source)
                    self.assertEqual(decl_layout.run(ctx), status)
                    self.assertEqual(path.read_text(), source)

    def test_adjacent_imports_align_across_a_continuation(self):
        self.assert_layout("""\
            module sample
            use a,only: x, &
                &y
            use longer, only : z
            ! Different group.
            use b, only: w
            end module
            """, """\
            module sample
            use a,      only: x, &
                &y
            use longer, only: z
            ! Different group.
            use b, only: w
            end module
            """)

    @unittest.skipUnless(shutil.which('findent'), 'structural indentation uses findent')
    def test_module_type_interface_and_nested_procedure_indentation(self):
        expected = dedent("""\
            ! Header.
            module sample
            type :: box
                integer :: n
              contains
                procedure, nopass :: check
            end type box
            interface
                subroutine process(n)
                    integer :: n
                end subroutine
            end interface
            contains
                subroutine check(x)
                    integer :: x
                    if (x > 0) then
                        call inner()
                    end if
                contains
                    subroutine inner()
                        call process(x)
                    end subroutine
                end subroutine
            end module
            """)
        flat = '\n'.join(line.lstrip() for line in expected.split('\n'))
        self.assertEqual(formatter.indent_source(flat), expected)
        self.assertEqual(formatter.indent_source(expected), expected)

    @unittest.skipUnless(shutil.which('findent') and shutil.which('gfortran'),
                         'requires findent and the Fortran preprocessor')
    def test_macro_argument_preserves_continued_character_data(self):
        source = ("#define SHOW(msg) print *, msg\n"
                  "program sample\n"
                  "  SHOW('input: &\n"
                  "  & file')\n"
                  "end program\n")
        formatted = formatter.reformat(formatter.indent_source(source))
        self.assertNotEqual(source, formatted)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'fixture.F90'
            def expanded_output(text):
                path.write_text(text)
                output = subprocess.check_output(['gfortran', '-E', str(path)], universal_newlines=True)
                return next(line.strip() for line in output.splitlines() if 'print *' in line)
            self.assertEqual(expanded_output(source), expanded_output(formatted))

    def test_cli_check_is_read_only_and_rewrite_is_idempotent(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stderr(StringIO()):
            path = Path(tmp) / 'fixture.f90'
            path.write_text(CONTINUATION)
            args = ['--quiet', str(path)]
            self.assertEqual(formatter.main(['--check'] + args), 1)
            self.assertEqual(path.read_text(), CONTINUATION)
            self.assertEqual(formatter.main(args), 0)
            self.assertEqual(path.read_text(), CONTINUATION.replace('parameter::', 'parameter ::'))
            self.assertEqual(formatter.main(['--check'] + args), 0)

    def test_write_guard_rejects_reordering_and_literal_or_comment_changes(self):
        source = "subroutine f()\ninteger :: a\ninteger :: b\nprint *, 'a  b' ! a  b\nend subroutine\n"
        with tempfile.TemporaryDirectory() as tmp, redirect_stderr(StringIO()):
            path = Path(tmp) / 'fixture.f90'
            path.write_text(source)
            for changed in (source.replace(':: a\ninteger :: b', ':: b\ninteger :: a'),
                            source.replace("'a  b'", "'a b'"), source.replace('! a  b', '! a b')):
                with patch.object(formatter, 'reformat', return_value=changed):
                    self.assertEqual(formatter.main(['--quiet', str(path)]), 2)
                    self.assertEqual(path.read_text(), source)


if __name__ == '__main__':
    unittest.main()
