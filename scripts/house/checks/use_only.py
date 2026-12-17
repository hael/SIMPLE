"""use_only -- every use statement names what it takes: `use mod, only: ...`.

The only-list is the importing module's dependency list, and gfortran warns about no unused import. Intrinsic
modules are read like any other; a rename list without `only:` is a finding.
"""
import re

from house.fsrc import blank_strings, statement_ranges, strip_comment

NAME = 'use_only'
SUMMARY = 'every use statement has an only-list'
LEDGER_RULES = ['use_only']
USE = re.compile(r'^use\b\s*(?:,\s*(?:non_)?intrinsic\s*)?(?:::)?\s*(\w+)\s*(,.*)?$', re.I)
ONLY = re.compile(r'^,\s*only\s*:', re.I)


def bare_uses(text):
    """[(line, module)]"""
    out, lines = [], text.split('\n')
    for first, last in statement_ranges(lines):
        if not re.match(r'^\s*use\b', lines[first], re.I):
            continue
        stmt = ' '.join(strip_comment(line).strip().strip('&').strip() for line in lines[first:last + 1]).strip()
        m = USE.match(blank_strings(stmt))
        if m and not ONLY.match(m.group(2) or ''):
            out.append((first + 1, 'use %s' % m.group(1)))
    return out


PLANTS = ['use mod_a', '    use, intrinsic :: iso_c_binding', 'use mod_a, b => c ! only: d', 'use :: mod_a']
CLEAN = ['use mod_a, only: b', 'use mod_a, &\n    &only: b', 'use, intrinsic :: iso_c_binding, only: c_ptr', 'use mod_a, only:',
         'use_it = 3', 'use(3) = 1', '! use mod_a', '    use_this(1)%x = 2']


def selftest():
    failed = 0
    for text, caught in [(t, True) for t in PLANTS] + [(t, False) for t in CLEAN]:
        if bool(bare_uses(text)) != caught:
            print('use_only: its %s case is judged wrongly: %s' % ('planted' if caught else 'clean', text))
            failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    return ctx.judge('use_only', {rel: bare_uses(ctx.read(rel)) for rel in ctx.sources()},
                     'name what the module takes: use <module>, only: <names>')
