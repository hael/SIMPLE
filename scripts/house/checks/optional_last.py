"""optional_last -- a procedure's optional dummy arguments come after all its required ones.

A required dummy listed after an optional one forces every caller that omits the optional to pass the
required one by keyword, and a positional call silently binds a same-typed actual to the wrong dummy.
Interface bodies and separate module procedures are read like any other argument list.

Arguments: path prefixes, to read only the sources under them.
"""
import re

from house.fsrc import split_depth0, statement_ranges, strip_comment

NAME = 'optional_last'
SUMMARY = "a procedure's optional dummy arguments come after all its required ones"
LEDGER_RULES = ['optional_last']

_HEADER = re.compile(r'^(?:(?:pure|elemental|recursive|impure|non_recursive|module|integer|real|logical|complex'
                     r'|character|double\s+precision|type\s*\(\s*\w+\s*\)|class\s*\(\s*\w+\s*\))(?:\s*\([^)]*\))?\s+)*'
                     r'(subroutine|function)\s+(\w+)\s*\(([^)]*)\)', re.I)
_END = re.compile(r'^end\s*(subroutine|function)\b|^contains\b', re.I)

PLANT = """subroutine late( a, b, c )
    integer,           intent(in) :: a
    integer, optional, intent(in) :: b
    real,              intent(in) :: c
end subroutine late"""
CLEAN = """module procedure late
pure real(dp) function fine( x, n, opt ) result( r )
    real(dp), intent(in) :: x(:)
    integer,  intent(in) :: n
    !> a comment, optional in words
    logical, optional, intent(in) :: opt
    r = 0.
end function fine
subroutine none()
end subroutine none"""


def statements(lines):
    """(first physical line, 1-based; comment-free statement) with continuations joined"""
    for first, last in statement_ranges(lines):
        parts = []
        for line in lines[first:last + 1]:
            code = strip_comment(line).strip()
            if code.startswith('&'):
                code = code[1:].lstrip()
            if code.endswith('&'):
                code = code[:-1].rstrip()
            if code:
                parts.append(code)
        if parts:
            yield first + 1, ' '.join(parts)


def header(stmt):
    m = _HEADER.match(stmt)
    if not m or re.match(r'^end\b', stmt, re.I):
        return None
    return m.group(2), [a.strip().lower() for a in m.group(3).split(',') if a.strip()]


def misordered(lines):
    """[(line, procedure, [required dummies after an optional])]"""
    out, cur = [], None
    for line, stmt in statements(lines):
        if cur is not None and (_END.match(stmt) or header(stmt)):
            start, name, args, opt = cur
            late, seen = [], False
            for a in args:
                if opt.get(a):
                    seen = True
                elif seen and a in opt:
                    late.append(a)
            if late:
                out.append((start, name, late))
            cur = None
        if cur is None:
            h = header(stmt)
            if h:
                cur = (line, h[0], h[1], {})
            continue
        if '::' not in stmt:
            continue
        attrs, names = stmt.split('::', 1)
        is_opt = any(t.strip().lower() == 'optional' for t in split_depth0(attrs, ','))
        for item in split_depth0(names, ','):
            name = re.sub(r'\(.*', '', item.split('=')[0]).strip().lower()
            if name in cur[2] and name not in cur[3]:
                cur[3][name] = is_opt
    return out


def selftest():
    failed = 0
    if [late for _, _, late in misordered(PLANT.split('\n'))] != [['c']]:
        print('optional_last: its plant is not caught')
        failed += 1
    if misordered(CLEAN.split('\n')):
        print('optional_last: its clean case is reported')
        failed += 1
    return 1 if failed else 0


def run(ctx):
    if selftest():
        return 1
    prefixes = tuple(a.rstrip('/') for a in ctx.args)
    found = {}
    for rel in ctx.sources():
        if not prefixes or any(rel == p or rel.startswith(p + '/') for p in prefixes):
            found[rel] = [(line, '%s: required after an optional: %s' % (name, ', '.join(late)))
                          for line, name, late in misordered(ctx.read(rel).split('\n'))]
    return ctx.judge('optional_last', found, 'move the required dummies ahead of the optional ones and update the callers')
