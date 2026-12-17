"""import_tiers -- no module imports from a tier above its own.

Six tiers, bottom to top (TIERS). The modules of one tier use each other freely; an import of a higher tier
is reported. A source belongs to the tier of the longest folder of TIERS that holds it; MODULES places
single modules apart from their folder, each with the reason.

An umbrella (a module of src/main/apis) has no tier: an import of it counts as an import of the modules that
declare the names taken from it, the names of the only-list, or, without one, the umbrella's names that the
importing file uses.

FROZEN lists the upward imports there still are, each with what removes it. It may only shrink: an upward
import that is not in it fails, and so does an entry that no source needs any more.

Test code may import anything and is not read: *_tester.f90, simple_test_* and the test folders.

The check's own plants (each caught, the clean tree silent) are checked on every run.
usage: scripts/simple_check.py import_tiers
       scripts/simple_check.py import_tiers --table    the tiers and the frozen imports
exit status: 0 every import points down or sideways, 1 one points up (or the check misses one of its plants)
"""
import os
import re

from fsrc import blank_strings, source_units, split_depth0, statement_ranges, strip_comment, tracked_fortran_files

NAME = 'import_tiers'
SUMMARY = 'no module imports from a tier above its own (foundation, primitives, run state, methods, workflows, programs)'

TIERS = [
    ('foundation', 'constants, text, files, arithmetic, processes: nothing of cryo-EM',
     ['src/defs', 'src/fileio', 'src/utils/text', 'src/utils/math', 'src/utils/structs', 'src/utils/parallel',
      'src/utils/runtime', 'src/utils/comm', 'src/utils/testing']),
    ('primitives', 'images, orientations, the CTF, optimizers: the objects of cryo-EM, whatever run they are in',
     ['src/main/image', 'src/main/image_processing', 'src/main/interp', 'src/main/ori', 'src/main/ctf', 'src/main/opt',
      'src/main/quality', 'src/main/mlx', 'src/utils/filter']),
    ('run state', 'what a run holds: the project, the command line and parameters, the queue, the GUI records',
     ['src/main/project', 'src/main/star', 'src/main/params', 'src/main/ui', 'src/utils/gui', 'src/utils/qsys',
      'src/utils/persistent_worker']),
    ('methods', 'the numerical work on the data, whatever workflow asks for it',
     ['src/main/pftc', 'src/main/cftc', 'src/main/volume', 'src/main/nu_filt', 'src/main/class', 'src/main/sigma2',
      'src/main/motion', 'src/main/preprocess', 'src/main/pick', 'src/main/cavg_quality', 'src/main/learn',
      'src/main/nano', 'src/main/flex', 'src/main/builder', 'src/utils/clustering']),
    ('workflows', 'how a run proceeds: strategies, stage controllers, the stream, what a step needs of the node',
     ['src/main/strategies', 'src/main/solve', 'src/main/refine3D', 'src/main/sieve', 'src/main/stream',
      'src/main/resources']),
    ('programs', 'what the user starts: commanders, routers, the viewer, the executables',
     ['src/main/commanders', 'src/main/exec', 'src/main/gtk', 'production']),
]
UMBRELLAS = 'src/main/apis'

# module -> (tier, reason): a module whose place in the tiers is not its folder's
MODULES = {
    'simple_commander_base': ('workflows', 'the abstract interface of a command: a workflow takes one as a dummy'),
    'simple_flex_pca_application': ('workflows', 'the run of flex_pca; its records and stages are methods'),
    'simple_flex_pca_project_gateway': ('workflows', 'the project steps of the flex_pca run'),
    'simple_flex_pca_state_service': ('workflows', 'the reconstructions of the flex_pca run'),
    'simple_starfile_wrappers': ('foundation', 'the C binding of the STAR file library: it knows no project'),
}

# (importing module, imported module) -> what removes the import
_RUN = 'move the body of the command to a run_<x>(cline) beside its strategy and call that'
FROZEN = {
    ('simple_calc_pspec_strategy', 'simple_commanders_euclid_distr'): _RUN + ' (calc_pspec_assemble)',
    ('simple_ctf_estimate_iter', 'simple_parameters'): 'iterate takes the search limits and switches it reads, not the parameters',
    ('simple_fractionate_model_strategy', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_fractionate_model_strategy', 'simple_commanders_resolest'): _RUN + ' (fsc_area_score)',
    ('simple_gui_project_builder', 'simple_motion_gain_helpers'): 'read the movie frames through a routine of image_processing',
    ('simple_image_msk', 'simple_parameters'): 'the mask settings it copies from the parameters become its argument',
    ('simple_imgarr_utils', 'simple_sp_project'): 'read_cavgs_into_imgarr takes the stack and the mask, or moves to project',
    ('simple_parameters', 'simple_atoms'): 'the element names and parse_element_list belong in simple_defs_atoms',
    ('simple_pcg_solver', 'simple_memory_monitor'): 'mem_monitor_init takes the interval, not the command line; then the monitor '
                                                    'is foundation',
    ('simple_pick_strategy', 'simple_commanders_cavgs'): _RUN + ' (cluster_cavgs)',
    ('simple_procimgstk', 'simple_sp_project'): 'the selections that read the particle rows of a project move to project',
    ('simple_ptcl_sieve2', 'simple_commanders_class_student'): 'the defaults the commanders set move into run_learn_class_student '
                                                               'and run_predict_classes',
    ('simple_ptcl_sieve2', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_ptcl_sieve2', 'simple_commanders_refine2d'): _RUN + ' (refine2D)',
    ('simple_ptcl_sieve2', 'simple_commanders_solve2d'): _RUN + ' (solve2D)',
    ('simple_refine2d_strategy', 'simple_commanders_imgops'): _RUN + ' (scale)',
    ('simple_refine2d_strategy', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_refine3d_flex_init', 'simple_commanders_flex_pca'): _RUN + ' (flex_pca)',
    ('simple_solve3d_utils', 'simple_commanders_volops'): _RUN + ' (symmetrize_map)',
}


def is_test(rel):
    return (rel.endswith('_tester.f90') or os.path.basename(rel).startswith('simple_test_')
            or '/test/' in rel or '/simple_test/' in rel)


def tier_of(rel, module):
    """index of the tier of a module in the source rel, -1 for an umbrella, None for a source no tier holds"""
    names = [t[0] for t in TIERS]
    if module in MODULES:
        return names.index(MODULES[module][0])
    if rel.startswith(UMBRELLAS + '/'):
        return -1
    best, found = '', None
    for i, (_, _, folders) in enumerate(TIERS):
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

    def __init__(self, sources):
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
        return self.home.get(module, '').startswith(UMBRELLAS + '/')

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
            if is_test(rel) or self.is_umbrella(module):
                continue
            words = None
            for line, target, names in imports(stmts):
                if target not in self.home or is_test(self.home[target]):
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


def findings(sources, frozen):
    """(problems, upward imports met, modules read)"""
    tree, problems, met = Tree(sources), [], {}
    tiers = {m: tier_of(rel, m) for m, rel in tree.home.items()}
    for module in sorted(tiers):
        if tiers[module] is None and not is_test(tree.home[module]):
            problems.append('%s: no tier holds this folder; add it to TIERS' % tree.home[module])
    for rel, line, module, target in tree.edges():
        a, b = tier_of(rel, module), tiers[target]
        if a is None or b is None or b <= a or (module, target) in met:
            continue
        met[(module, target)] = rel
        if (module, target) not in frozen:
            problems.append('%s:%d: %s (%s) imports %s (%s, %s)' % (
                rel, line, module, TIERS[a][0], target, TIERS[b][0], os.path.dirname(tree.home[target])))
    for pair in sorted(set(frozen) - set(met)):
        problems.append('the frozen import %s > %s is gone; delete its entry in scripts/checks/import_tiers.py' % pair)
    return problems, met, len(tiers)


def unit(name, *uses):
    return '\n'.join(['module ' + name] + list(uses) + ['implicit none', 'contains', 'subroutine s_' + name + '()',
                                                       'end subroutine s_' + name, 'end module ' + name])


CLEAN = {
    'src/defs/low.f90': unit('low'),
    'src/main/image/img.f90': unit('img', 'use low, only: s_low', 'use low2'),
    'src/main/image/low2.f90': unit('low2'),
    'src/main/apis/api.f90': 'module api\nuse low\nuse img, only: s_img\nuse run, only: s_run\nend module api',
    'src/main/strategies/run.f90': unit('run', 'use img, only: &', '    &s_img'),
    # a bare import of an umbrella counts only for the names the file uses
    'src/main/ori/bare.f90': unit('bare', 'use api').replace('()\n', '()\ncall s_img() ! s_run\n', 1),
    'src/main/commanders/cmd.f90': unit('cmd', 'use run, only: s_run'),
    'src/main/ori/x_tester.f90': unit('x_tester', 'use cmd, only: s_cmd'),
    'src/main/params/par.f90': unit('par', 'use img, only: s_img'),
}
PLANTS = [  # (what is planted, the source, the module it must be caught importing)
    ('a primitive that imports the run state', {'src/main/image/up.f90': unit('up', 'use par, only: s_par')}, 'par'),
    ('a direct import', {'src/main/image/up.f90': unit('up', 'use run, only: s_run')}, 'run'),
    ('an import inside a procedure', {'src/main/image/up.f90': 'module up\ncontains\nsubroutine a()\n    use run, only: &\n'
                                      '        &s_run\nend subroutine a\nend module up'}, 'run'),
    ('an import through an umbrella', {'src/main/image/up.f90': unit('up', 'use api, only: s_run')}, 'run'),
    ('a bare import of an umbrella', {'src/main/image/up.f90':
                                      unit('up', 'use api').replace('()\n', '()\ncall s_run()\n', 1)}, 'run'),
    ("a submodule's import", {'src/main/image/up.f90': 'submodule (img) up\nuse cmd, only: s_cmd\nend submodule up'}, 'cmd'),
]


def selftest():
    failed = 0
    if findings(CLEAN, {})[0]:
        print('import_tiers: its clean tree is reported: %s' % findings(CLEAN, {})[0])
        failed += 1
    for what, source, target in PLANTS:
        problems = findings(dict(CLEAN, **source), {})[0]
        if len(problems) != 1 or 'imports %s (' % target not in problems[0]:
            print('import_tiers: its plant is not caught: %s' % what)
            failed += 1
    if len(findings(CLEAN, {('img', 'run'): 'gone'})[0]) != 1:
        print('import_tiers: its plant is not caught: a frozen import that is gone')
        failed += 1
    return failed


def table():
    for i, (name, what, folders) in reversed(list(enumerate(TIERS))):
        print('%d %-11s %s' % (i + 1, name, what))
        print('  %-11s %s' % ('', ' '.join(f.replace('src/main/', '').replace('src/', '') for f in folders)))
    print('\nplaced apart from their folder:')
    for module in sorted(MODULES):
        print('  %-34s %-10s %s' % ((module,) + MODULES[module]))
    print('\nfrozen upward imports: %d' % len(FROZEN))
    for pair in sorted(FROZEN):
        print('  %s > %s: %s' % (pair + (FROZEN[pair],)))


def run(ctx):
    if selftest():
        return 1
    if '--table' in ctx.args:
        table()
        return 0
    sources = {}
    for rel in tracked_fortran_files(ctx.root):
        if rel.startswith(('src/', 'production/')):
            with open(os.path.join(ctx.root, rel), encoding='utf-8', errors='replace') as fh:
                sources[rel.replace(os.sep, '/')] = fh.read()
    problems, met, nmodules = findings(sources, FROZEN)
    if problems:
        print('import_tiers: %d problem(s). A module imports from its own tier or a lower one: move the module to '
              'the tier of what it needs, or call the routine below the one imported:' % len(problems))
        for problem in problems:
            print('   ' + problem)
        return 1
    if ctx.verbose:
        print('import_tiers: %d modules in %d tiers; %d upward import(s), all frozen' % (nmodules, len(TIERS), len(met)))
    return 0
