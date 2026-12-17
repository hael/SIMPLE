"""code_forms -- the forms of Fortran the house does not write. One rule, with a ledger of its own, for each:

  block             a `block` construct: declare at the top; a passage that needs a scope is a procedure
  goto              `goto`: restructure
  doc_comment       a Doxygen comment, opened with `!>`, `!<` or `!!` or holding a command (`\\brief`, `\\param`, `@p`):
                    comments open with `!` and are plain text
  operator_block    an `interface operator(...)` or `interface assignment(=)` block: bind the operator to its type
  macro_line        a THROW_HARD or THROW_WARN call continued over lines: the preprocessor flattens it into invalid
                    code; put a long message in a named variable
  char_constructor  a typed character constructor whose first element is no literal, passed straight as an argument:
                    gfortran 15 and 16 size the temporary by the element and overrun it; assign it to a local first
"""
import re

from house.fsrc import blank_strings, comment_start, statement_ranges

NAME = 'code_forms'
SUMMARY = 'no block, goto, Doxygen comment, operator interface block, continued THROW macro or unsafe character constructor'
ADVICE = {
    'block': 'declare at the top of the procedure, or make the passage a procedure',
    'goto': 'restructure the control flow',
    'doc_comment': 'open the comment with `!` and write it without Doxygen commands',
    'operator_block': 'bind the operator to its type (generic :: operator(+) => ...)',
    'macro_line': 'keep the macro call on one line; put a long message in a named variable',
    'char_constructor': 'assign the constructor to a local first',
}
LEDGER_RULES = sorted(ADVICE)
BLOCK = re.compile(r'^\s*(\w+\s*:\s*)?block\s*$', re.I)
GOTO = re.compile(r'\bgo\s*to\b\s*[\d(]', re.I)
OPERATOR = re.compile(r'^\s*interface\s+(operator|assignment)\s*\(', re.I)
MACRO = re.compile(r'\bTHROW_(HARD|WARN)\b')
CONSTRUCTOR = re.compile(r'\[\s*character\s*\(\s*(len\s*=\s*)?[^)]*\)\s*::', re.I)
DOXYGEN = re.compile(r'^![<>!]|(?<![\w\\@/])[\\@](brief|param|return|author|p)\b')
LITERAL = re.compile(r"('[^']*')+|(\"[^\"]*\")+")


def first_element(text):
    """a constructor's first element, up to its first comma or close at depth 0"""
    depth = 0
    for k, c in enumerate(text):
        if c in '([':
            depth += 1
        elif c in ')]':
            if depth == 0:
                return text[:k].strip()
            depth -= 1
        elif c == ',' and depth == 0:
            return text[:k].strip()
    return text.strip()


def split_lines(lines):
    """[(code with its strings blanked, comment)]; a `!` in a string, continued or not, starts no comment"""
    out, quote = [], None
    for line in lines:
        if quote is None and line.lstrip().startswith('#'):
            out.append(('', ''))
            continue
        opened = quote
        bang, quote = comment_start(line, quote)
        code = line[:bang]
        if not code.rstrip().endswith('&'):
            quote = None
        out.append((blank_strings(opened + code)[1:] if opened else blank_strings(code), line[bang:]))
    return out


def forms(text):
    """{rule: [(line, text)]}"""
    found = {rule: [] for rule in ADVICE}
    lines = text.split('\n')
    parts = split_lines(lines)
    for n, (code, comment) in enumerate(parts, 1):
        shown = lines[n - 1].strip()
        for rule, hit in (('block', BLOCK.match(code)), ('goto', GOTO.search(code)), ('operator_block', OPERATOR.match(code)),
                          ('doc_comment', DOXYGEN.search(comment)),
                          ('macro_line', MACRO.search(code) and code.rstrip().endswith('&'))):
            if hit:
                found[rule].append((n, shown))
    for first, last in statement_ranges(lines):
        joined = ' '.join(parts[k][0].strip().strip('&').strip() for k in range(first, last + 1))
        for m in CONSTRUCTOR.finditer(joined):
            element = first_element(joined[m.end():])
            before = joined[:m.start()]
            if element and not LITERAL.fullmatch(element) and before.count('(') > before.count(')'):
                found['char_constructor'].append((first + 1, lines[first].strip()))
    return found


PLANTS = [
    ('block', 'subroutine a()\n    block\n        integer :: i\n    end block'),
    ('block', '    inner: block'),
    ('goto', '    if( bad ) goto 100'),
    ('goto', '    go to 20'),
    ('doc_comment', '!> brief'),
    ('doc_comment', '    integer :: i !> the index'),
    ('doc_comment', '    integer :: i !< the index'),
    ('doc_comment', '!! more of it'),
    ('doc_comment', '! \\brief  adds'),
    ('doc_comment', '! the sum of @p a and b'),
    ('doc_comment', '! \\param[in] a the first'),
    ('operator_block', 'interface operator(+)'),
    ('operator_block', 'interface assignment (=)'),
    ('macro_line', "    THROW_HARD('first part '//&\n        &'second part')"),
    ('char_constructor', "    call run([character(len=8) :: dir//'a', 'b'])"),
    ('char_constructor', "    call run([character(len=8) :: &\n        &dir, 'b'])"),
]
CLEAN = [
    '    block_size = 3 ! the block of a goto 10', "    msg = 'block goto 10 !> x'", '    call goto_next(1)',
    "    THROW_HARD('one line')", "    THROW_HARD(msg) ! said by &", 'interface run\n    module procedure a\nend interface run',
    "    names = [character(len=8) :: dir, 'b']", "    call run([character(len=8) :: 'a', dir])",
    "    msg = 'a string &\n        &continued !> here'", 'end block data_x', '#define goto 10',
    '! after a component: a < b', '!@descr: what it holds', '!@example mlx_rfftn', '! <package>\\bin\\run.exe', '! \\PI token',
]


def selftest():
    failed = 0
    for rule, text in PLANTS:
        if not forms(text)[rule]:
            print('code_forms: its plant is not caught as %s: %s' % (rule, text))
            failed += 1
    for text in CLEAN:
        for rule, hits in forms(text).items():
            if hits:
                print('code_forms: its clean case is reported as %s: %s' % (rule, text))
                failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    found = {rule: {} for rule in ADVICE}
    for rel in ctx.sources():
        for rule, hits in forms(ctx.read(rel)).items():
            found[rule][rel] = hits
    return max([ctx.judge(rule, found[rule], ADVICE[rule]) for rule in LEDGER_RULES])
