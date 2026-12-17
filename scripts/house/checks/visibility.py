"""visibility -- a library module says what it exports. Two rules:

  visibility        a module has a bare `private`, so that only its `public ::` list leaves it
  public_attribute  no declaration of a module carries a `public` attribute: the list at the top is the one place

Read are the modules of the sources that are neither test code (TEST_CODE) nor under PUBLIC_BY_DEFAULT, the
folders of constants and behaviourless types, whose modules export all they hold.
"""
import re

from house.fsrc import blank_strings, fortran_statements, source_units

NAME = 'visibility'
SUMMARY = 'a library module restricts its interface with a bare private and lists its exports in one place'
LEDGER_RULES = ['public_attribute', 'visibility']
OPEN = re.compile(r'^(?:abstract\s+)?interface\b|^type\b(?!\s*\()', re.I)
CLOSE = re.compile(r'^end\s*(?:interface|type)\b', re.I)


def survey(body):
    """(has a bare private, [names of statements with a public attribute]) of a module's specification part"""
    restricts, attributes, depth = False, [], 0
    for stmt in fortran_statements(body):
        low = blank_strings(stmt).lower()
        if CLOSE.match(low):
            depth -= 1
            continue
        if depth == 0:
            if low == 'contains':
                break
            if low == 'private':
                restricts = True
            elif '::' in low and re.search(r',\s*public\b', low.split('::', 1)[0]):
                attributes.append(stmt.split('::', 1)[1].strip())
        if OPEN.match(low):
            depth += 1
    return restricts, attributes


PLANT = 'module a\nimplicit none\npublic :: b\ninteger, public :: c\ntype, public :: t\nprivate\nend type t\nend module a'
CLEAN = ('module a\nimplicit none\npublic :: b, t\nprivate\ntype :: t\n    integer, public :: c\nend type t\n'
         'contains\nsubroutine b()\nend subroutine b\nend module a')


def selftest():
    failed = 0
    if survey(PLANT.split('\n')) != (False, ['c', 't']):
        print('visibility: its plant is read as %s' % (survey(PLANT.split('\n')),))
        failed += 1
    if survey(CLEAN.split('\n')) != (True, []):
        print('visibility: its clean case is read as %s' % (survey(CLEAN.split('\n')),))
        failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    open_modules, attributes = {}, {}
    free = tuple(d + '/' for d in ctx.profile.PUBLIC_BY_DEFAULT)
    for rel in ctx.sources():
        if ctx.is_test(rel) or rel.startswith(free):
            continue
        lines = ctx.read(rel).split('\n')
        for name, parent, body in source_units(lines):
            if parent is not None:
                continue
            restricts, names = survey(body)
            if not restricts:
                open_modules[rel] = [(lines.index(body[0]) + 1, 'module %s has no bare private' % name)]
            attributes[rel] = [(lines.index(body[0]) + 1, 'public attribute on %s' % n) for n in names]
    return max(ctx.judge('visibility', open_modules, 'list the exports in `public ::` and add a bare `private`'),
               ctx.judge('public_attribute', attributes, 'list the name in the `public ::` statement instead'))
