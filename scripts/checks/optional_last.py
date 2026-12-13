"""optional_last -- a procedure's optional dummy arguments come after all its required ones.

A required dummy listed after an optional one forces every caller that omits the optional to pass the
required one by keyword, and a positional call silently binds a same-typed actual to the wrong dummy
(skill simple-modern-fortran, Local Conventions). Reported, as file:line: procedure, is every subroutine
or function of a tracked .f90 file outside src/extlibs whose argument list puts a required dummy after an
optional one; interface bodies and separate module procedures are read like any other.

The check's own plants (one caught, one clean) are checked on every run.
usage: scripts/simple_check.py optional_last [path prefix ...]
exit status: 0 every list ends in its optionals, 1 one does not (or the check misses one of its plants)
"""
import os
import re

from fsrc import split_depth0, statement_ranges, strip_comment, tracked_fortran_files

NAME = 'optional_last'
SUMMARY = "a procedure's optional dummy arguments come after all its required ones"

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
    bad, nfiles = 0, 0
    for rel in tracked_fortran_files(ctx.root):
        if prefixes and not any(rel == p or rel.startswith(p + '/') for p in prefixes):
            continue
        nfiles += 1
        with open(os.path.join(ctx.root, rel), encoding='utf-8', errors='replace') as fh:
            lines = fh.read().split('\n')
        for line, name, late in misordered(lines):
            print('%s:%d: %s: required after an optional: %s' % (rel, line, name, ', '.join(late)))
            bad += 1
    if bad:
        print('optional_last: %d procedure(s) list a required dummy after an optional one; move the required '
              'dummies ahead of the optionals and update the callers' % bad)
        return 1
    if ctx.verbose:
        print('optional_last: every argument list of %d sources ends in its optionals' % nfiles)
    return 0
