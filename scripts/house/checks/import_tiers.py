"""import_tiers -- no module imports from a tier above its own.

The tiers are the profile's (TIERS, bottom to top, each with its folders). The modules of one tier use each other
freely; an import of a higher tier is reported. A source belongs to the tier of the longest folder of TIERS that
holds it; MODULES places single modules apart from their folder, each with the reason.

An umbrella (a module under UMBRELLAS) has no tier: an import of it counts as an import of the modules that
declare the names taken from it, the names of the only-list, or, without one, the umbrella's names that the
importing file uses.

FROZEN lists the upward imports there still are, each with what removes it. It may only shrink: an upward
import that is not in it fails, and so does an entry that no source needs any more.

Test code (TEST_CODE) may import anything and is not read. The check's own plants, on a small tree with tiers of
its own, are checked on every run. Argument: --table prints the tiers and the frozen imports.
"""
import os
import re

from house.fsrc import blank_strings, source_units, split_depth0, statement_ranges, strip_comment

NAME = 'import_tiers'
SUMMARY = 'no module imports from a tier above its own (scripts/house_profile.py holds the tiers)'


class Tiers(object):
    """the tiers of one repository: TIERS is [(name, what it holds, [folders])], bottom to top"""

    def __init__(self, tiers, modules, umbrellas, frozen, is_test):
        self.tiers, self.modules, self.umbrellas = tiers, modules, umbrellas
        self.frozen, self.is_test = frozen, is_test
        self.names = [t[0] for t in tiers]

    def is_umbrella(self, rel):
        return bool(self.umbrellas) and rel.startswith(self.umbrellas + '/')

    def of(self, rel, module):
        """index of the tier of a module in the source rel, -1 for an umbrella, None for a source no tier holds"""
        if module in self.modules:
            return self.names.index(self.modules[module][0])
        if self.is_umbrella(rel):
            return -1
        best, found = '', None
        for i, (_, _, folders) in enumerate(self.tiers):
            for folder in folders:
                if rel.startswith(folder + '/') and len(folder) > len(best):
                    best, found = folder, i
        return found


USE = re.compile(r'^use\b\s*(?:,\s*(intrinsic|non_intrinsic)\s*)?(?:::)?\s*(\w+)\s*(?:,\s*(only\s*:)?\s*(.*))?$', re.I)
_PROC = re.compile(r'^(?!end\b)(?:[\w\s=*,:]|\([^()]*(?:\([^()]*\)[^()]*)*\))*?\b(?:subroutine|function)\s+(\w+)', re.I)
_TYPE = re.compile(r'^type\b(?:\s*,[^:]*)?(?:::|\s)\s*(\w+)\s*$', re.I)
_IFACE = re.compile(r'^interface\s+(\w+)\s*$', re.I)
_DECL = re.compile(r'^(?:integer|real|logical|complex|character|type\s*\(|class\s*\(|double\s+precision|enumerator)', re.I)
_OPEN = re.compile(r'^(?:abstract\s+)?interface\b|^type\b(?!\s*\()', re.I)
_CLOSE = re.compile(r'^end\s*(?:interface|type)\b', re.I)


def statements(lines):
    """(line number, comment-free statement) with continuations joined"""
    for first, last in statement_ranges(lines):
        parts = []
        for line in lines[first:last + 1]:
            code = strip_comment(line).strip()
            if code.startswith('&'):
                code = code[1:].lstrip()
            parts.append(code[:-1].rstrip() if code.endswith('&') else code)
        text = ' '.join(p for p in parts if p)
        if text and not text.startswith('#'):
            yield first + 1, text


def imports(stmts):
    """[(line, module, names)] of the use statements; names is None without an only-list"""
    out = []
    for line, text in stmts:
        m = USE.match(text)
        if m and (m.group(1) or '').lower() != 'intrinsic':
            names = None
            if m.group(3):
                names = [n.split('=>')[-1].strip().lower() for n in split_depth0(m.group(4), ',') if n.strip()]
            out.append((line, m.group(2).lower(), names))
    return out


def declared(stmts):
    """the names a module declares at its own level: procedures, types, interfaces, constants, variables"""
    names, depth, contained = set(), 0, False
    for _, text in stmts:
        if re.match(r'^contains\s*$', text, re.I) and depth == 0:
            contained = True
        m = _PROC.match(text) if contained else None
        if m:
            names.add(m.group(1).lower())
        if contained:
            continue
        if _CLOSE.match(text):
            depth -= 1
            continue
        if depth == 0:
            for pattern in (_TYPE, _IFACE):
                m = pattern.match(text)
                if m:
                    names.add(m.group(1).lower())
            if _DECL.match(text) and '::' in text:
                for item in split_depth0(text.split('::', 1)[1], ','):
                    m = re.match(r'\s*(\w+)', item)
                    if m:
                        names.add(m.group(1).lower())
        if _OPEN.match(text):
            depth += 1
    return names


class Tree(object):
    """the modules of a set of sources {path: text} and what they import"""

    def __init__(self, sources, tiers):
        self.tiers = tiers
        self.sources, self.home, self.stmts, self.units = sources, {}, {}, []
        for rel in sorted(sources):
            for name, parent, body in self.units_of(sources[rel]):
                stmts = list(statements(body))
                first = sources[rel].split('\n').index(body[0]) if body else 0
                self.units.append((rel, parent or name, first, stmts))
                if parent is None:
                    self.home[name], self.stmts[name] = rel, stmts
        self._names = {}

    @staticmethod
    def units_of(text):
        lines = text.split('\n')
        units = source_units(lines)
        if units:
            return units
        for line in lines:
            m = re.match(r'^\s*program\s+(\w+)', line, re.I)
            if m:
                return [(m.group(1).lower(), None, lines)]
        return []

    def is_umbrella(self, module):
        return self.tiers.is_umbrella(self.home.get(module, ''))

    def umbrella_names(self, module, seen=()):
        """{name: declaring module} of an umbrella, umbrellas it re-exports included"""
        if module not in self._names:
            table = {}
            for _, target, names in imports(self.stmts[module]):
                if target not in self.home or target in seen:
                    continue
                if self.is_umbrella(target):
                    inner = self.umbrella_names(target, seen + (module,))
                    table.update(inner if names is None else {n: inner[n] for n in names if n in inner})
                else:
                    table.update((n, target) for n in (declared(self.stmts[target]) if names is None else names))
            self._names[module] = table
        return self._names[module]

    def edges(self):
        """(source, line, importing module, imported module), umbrellas replaced by the declaring modules"""
        for rel, module, first, stmts in self.units:
            if self.tiers.is_test(rel) or self.is_umbrella(module):
                continue
            words = None
            for line, target, names in imports(stmts):
                if target not in self.home or self.tiers.is_test(self.home[target]):
                    continue
                if not self.is_umbrella(target):
                    yield rel, first + line, module, target
                    continue
                table = self.umbrella_names(target)
                if names is None:
                    if words is None:
                        code = ' '.join(blank_strings(text) for _, text in stmts if not USE.match(text))
                        words = set(re.findall(r'(?<![%\w])[a-z]\w*', re.sub(r'%\s+', '%', code.lower())))
                        words -= declared(stmts)
                    names = words & set(table)
                for owner in sorted({table[n] for n in names if n in table} - {module}):
                    yield rel, first + line, module, owner


def findings(sources, tiers):
    """(problems, upward imports met, modules read)"""
    tree, problems, met = Tree(sources, tiers), [], {}
    place = {m: tiers.of(rel, m) for m, rel in tree.home.items()}
    for module in sorted(place):
        if place[module] is None and not tiers.is_test(tree.home[module]):
            problems.append('%s: no tier holds this folder; add it to TIERS' % tree.home[module])
    for rel, line, module, target in tree.edges():
        a, b = tiers.of(rel, module), place[target]
        if a is None or b is None or b <= a or (module, target) in met:
            continue
        met[(module, target)] = rel
        if (module, target) not in tiers.frozen:
            problems.append('%s:%d: %s (%s) imports %s (%s, %s)' % (
                rel, line, module, tiers.names[a], target, tiers.names[b], os.path.dirname(tree.home[target])))
    for pair in sorted(set(tiers.frozen) - set(met)):
        problems.append('the frozen import %s > %s is gone; delete its entry in scripts/house_profile.py' % pair)
    for module in sorted(set(tiers.modules) - set(place)):
        problems.append('MODULES places %s, which no source holds; delete its entry in scripts/house_profile.py' % module)
    return problems, met, len(place)


def unit(name, *uses):
    return '\n'.join(['module ' + name] + list(uses) + ['implicit none', 'contains', 'subroutine s_' + name + '()',
                                                       'end subroutine s_' + name, 'end module ' + name])


PLAIN = [('bottom', '', ['src/low']), ('middle', '', ['src/mid']), ('holder', '', ['src/mid/held']),
         ('upper', '', ['src/up']), ('top', '', ['production'])]


def small(modules=None, frozen=()):
    return Tiers(PLAIN, modules or {}, 'src/api', frozen, lambda rel: rel.endswith('_tester.f90'))


CLEAN = {
    'src/low/low.f90': unit('low'),
    'src/mid/img.f90': unit('img', 'use low, only: s_low', 'use low2'),
    'src/mid/low2.f90': unit('low2'),
    'src/api/api.f90': 'module api\nuse low\nuse img, only: s_img\nuse run, only: s_run\nend module api',
    'src/up/run.f90': unit('run', 'use img, only: &', '    &s_img'),
    # a bare import of an umbrella counts only for the names the file uses
    'src/mid/bare.f90': unit('bare', 'use api').replace('()\n', '()\ncall s_img() ! s_run\n', 1),
    'production/cmd.f90': unit('cmd', 'use run, only: s_run'),
    'src/mid/x_tester.f90': unit('x_tester', 'use cmd, only: s_cmd'),
    'src/mid/held/par.f90': unit('par', 'use img, only: s_img'),
}
PLANTS = [  # (what is planted, the source, the module it must be caught importing)
    ('an import from a folder inside its own', {'src/mid/up.f90': unit('up', 'use par, only: s_par')}, 'par'),
    ('a direct import', {'src/mid/up.f90': unit('up', 'use run, only: s_run')}, 'run'),
    ('an import inside a procedure', {'src/mid/up.f90': 'module up\ncontains\nsubroutine a()\n    use run, only: &\n'
                                      '        &s_run\nend subroutine a\nend module up'}, 'run'),
    ('an import through an umbrella', {'src/mid/up.f90': unit('up', 'use api, only: s_run')}, 'run'),
    ('a bare import of an umbrella', {'src/mid/up.f90':
                                      unit('up', 'use api').replace('()\n', '()\ncall s_run()\n', 1)}, 'run'),
    ("a submodule's import", {'src/mid/up.f90': 'submodule (img) up\nuse cmd, only: s_cmd\nend submodule up'}, 'cmd'),
]


def selftest():
    failed = 0
    if findings(CLEAN, small())[0]:
        print('import_tiers: its clean tree is reported: %s' % findings(CLEAN, small())[0])
        failed += 1
    for what, source, target in PLANTS:
        problems = findings(dict(CLEAN, **source), small())[0]
        if len(problems) != 1 or 'imports %s (' % target not in problems[0]:
            print('import_tiers: its plant is not caught: %s' % what)
            failed += 1
    for what, tiers in (('a frozen import that is gone', small(frozen={('img', 'run'): 'gone'})),
                        ('a module placed that no source holds', small(modules={'none': ('top', 'gone')})),
                        ('a module placed below what it imports', small(modules={'run': ('bottom', 'plant')}))):
        if len(findings(CLEAN, tiers)[0]) != 1:
            print('import_tiers: its plant is not caught: %s' % what)
            failed += 1
    return failed


def table(tiers):
    for i, (name, what, folders) in reversed(list(enumerate(tiers.tiers))):
        print('%d %-14s %s' % (i + 1, name, what))
        print('  %-14s %s' % ('', ' '.join(f.replace('src/main/', '').replace('src/', '') for f in folders)))
    print('\nplaced apart from their folder:')
    for module in sorted(tiers.modules):
        print('  %-34s %-10s %s' % ((module,) + tuple(tiers.modules[module])))
    print('\nfrozen upward imports: %d' % len(tiers.frozen))
    for pair in sorted(tiers.frozen):
        print('  %s > %s: %s' % (pair + (tiers.frozen[pair],)))


def run(ctx):
    if selftest():
        return 1
    p = ctx.profile
    tiers = Tiers(p.TIERS, p.MODULES, p.UMBRELLAS, p.FROZEN, ctx.is_test)
    if '--table' in ctx.args:
        table(tiers)
        return 0
    sources = {rel: ctx.read(rel) for rel in ctx.sources() if not rel.startswith('scripts/')}
    problems, met, nmodules = findings(sources, tiers)
    if problems:
        print('import_tiers: %d problem(s). A module imports from its own tier or a lower one: move the module to '
              'the tier of what it needs, or call the routine below the one imported:' % len(problems))
        for problem in problems:
            print('   ' + problem)
        return 1
    if ctx.verbose:
        print('import_tiers: %d modules in %d tiers; %d upward import(s), all frozen' % (nmodules, len(p.TIERS), len(met)))
    return 0
