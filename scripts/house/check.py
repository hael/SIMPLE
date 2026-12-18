#!/usr/bin/env python3
"""check.py -- the static checks SIMPLE, XEMA and mlx-fortran share, behind one entry point.

    scripts/house/check.py [--root ROOT] [--verbose] all
    scripts/house/check.py [--root ROOT] [--verbose] <check> [check arguments]
    scripts/house/check.py --list
    scripts/house/check.py --lower           lower the ledger to what the tree still holds
    scripts/house/check.py --freeze RULE     enter today's findings of a rule the ledger does not know yet
    scripts/house/check.py --stamp           write MANIFEST (in the repository that holds the master copy)
    scripts/house/check.py --copy-to ROOT    copy this folder into another checkout (master copy only)

This folder is the same, byte for byte, in the three repositories (check house_copy). SIMPLE holds the master
copy: change it there, stamp it and copy it. It also holds the formatter of declarations, align_fortran_decls.py, and
the texts the three share: fortran_policy.md, declaration_layout.md, documentation_policy.md and agents_blocks.md; after a change to the last
run `check.py instructions --write` in each repository. What differs between the repositories is in two files of their
own:
  scripts/house_profile.py   the folders, the import tiers, what is test code, the checks of the repository alone
  scripts/house_ledger.txt   the findings a rule still allows, as `rule count path`; a count may only fall

`all` runs every shared check, then the repository's own (LOCAL of the profile, modules of scripts/checks/), goes
on after a failure so that one run reports everything, and exits with the worst status. A check is a module with
NAME, SUMMARY and run(ctx); it prints what it found and returns 0 (consistent), 1 (a problem found) or 2 (a source
it reads is missing). Python 3.7, standard library only.
"""
import argparse
import hashlib
import importlib
import importlib.util
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
# the shared checks in the order they run; a repository cannot leave one out
SHARED = ['house_copy', 'instructions', 'descr', 'guide_imports', 'omp_allocatable', 'submodule_linkage',
          'import_tiers', 'comment_refs', 'optional_last', 'code_forms', 'use_only', 'visibility', 'decl_layout',
          'doc_layout', 'human_docs']
LEDGER = os.path.join('scripts', 'house_ledger.txt')
PROFILE = os.path.join('scripts', 'house_profile.py')


def use_scripts_path():
    """scripts/ first on the path and this folder off it: `checks` is the repository's own package"""
    sys.path[:] = [SCRIPTS] + [p for p in sys.path if os.path.abspath(p or '.') not in (HERE, SCRIPTS)]


def load_profile(root):
    path = os.path.join(root, PROFILE)
    if not os.path.isfile(path):
        path = os.path.join(SCRIPTS, 'house_profile.py')
    spec = importlib.util.spec_from_file_location('house_profile', path)
    profile = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(profile)
    return profile


def read_ledger(root):
    """{rule: {path: count}}"""
    table, path = {}, os.path.join(root, LEDGER)
    if os.path.isfile(path):
        with open(path, encoding='utf-8') as fh:
            for n, line in enumerate(fh, 1):
                words = line.split('#', 1)[0].split(None, 2)
                if not words:
                    continue
                if len(words) != 3 or not words[1].isdigit():
                    raise SystemExit('%s:%d: not `rule count path`' % (LEDGER, n))
                table.setdefault(words[0], {})[words[2].strip()] = int(words[1])
    return table


def write_ledger(root, table):
    head = ['# What each rule of scripts/house/ still allows: `rule count path`. A count may only fall:',
            '# scripts/house/check.py --lower writes the counts the tree has reached.']
    for rule in sorted(table):
        files = {p: n for p, n in table[rule].items() if n}
        if files:
            head += ['', '# %s: %d in %d files' % (rule, sum(files.values()), len(files))]
            head += ['%s %d %s' % (rule, files[p], p) for p in sorted(files)]
    with open(os.path.join(root, LEDGER), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(head) + '\n')


class Context(object):
    """one run over one tree: its profile, its sources and its ledger"""

    def __init__(self, root, verbose=False, args=(), profile=None):
        self.root, self.verbose, self.args = root, verbose, list(args)
        self._profile, self._ledger, self._files, self._sources, self._texts = profile, None, None, None, {}
        self.counts = {}          # rule -> {path: findings}, what judge() has seen
        self.below = []           # the rules with a ledger entry above what the tree holds

    @property
    def profile(self):
        if self._profile is None:
            self._profile = load_profile(self.root)
        return self._profile

    @property
    def ledger(self):
        if self._ledger is None:
            self._ledger = read_ledger(self.root)
        return self._ledger

    def files(self):
        """the files of the tree that git tracks or would track"""
        if self._files is None:
            from house.fsrc import working_files
            self._files = working_files(self.root)
        return self._files

    def sources(self):
        """the Fortran sources under the profile's folders, vendored ones (src/extlibs) left out"""
        if self._sources is None:
            tops = tuple(d + '/' for d in self.profile.FORTRAN_DIRS)
            self._sources = [f for f in self.files() if f.lower().endswith('.f90') and f.startswith(tops)
                             and not f.startswith('src/extlibs/')]
            if not self._sources:
                raise SystemExit('check: no Fortran source under %s in %s' % (', '.join(self.profile.FORTRAN_DIRS), self.root))
        return self._sources

    def read(self, rel):
        if rel not in self._texts:
            from house.fsrc import read_text
            self._texts[rel] = read_text(os.path.join(self.root, rel))
        return self._texts[rel]

    def is_test(self, rel):
        return any(re.search(p, rel) for p in self.profile.TEST_CODE)

    def judge(self, rule, found, advice):
        """found is {path: [(line, text)]}. 0 when no file has more findings than the ledger allows, else 1 with
        the findings of the files above it; a file below its entry is named, and passes"""
        allowed = self.ledger.get(rule, {})
        found = {rel: hits for rel, hits in found.items() if hits}
        self.counts[rule] = {rel: len(hits) for rel, hits in found.items()}
        above = [rel for rel in sorted(found) if len(found[rel]) > allowed.get(rel, 0)]
        for rel in above:
            for line, text in found[rel][:20]:
                print('%s:%d: %s: %s' % (rel, line, rule, text))
            if len(found[rel]) > 20:
                print('%s: %s: ... and %d more' % (rel, rule, len(found[rel]) - 20))
            if rel in allowed:
                print('%s: %s: %d, the ledger allows %d' % (rel, rule, len(found[rel]), allowed[rel]))
        if above:
            print('%s: %s' % (rule, advice))
        below = [rel for rel in allowed if len(found.get(rel, ())) < allowed[rel]]
        if below:
            self.below.append(rule)
            print('%s: %d file(s) are below their ledger entry (%s); run scripts/house/check.py --lower'
                  % (rule, len(below), sorted(below)[0]))
        if self.verbose and not above:
            print('%s: %d finding(s) left in the ledger' % (rule, sum(self.counts[rule].values())))
        return 1 if above else 0


def load(name):
    return importlib.import_module(('house.checks.' if name in SHARED else 'checks.') + name)


def run_check(name, ctx):
    """a check's status; a check that stops with SystemExit (an unreadable input) is a failure, not an abort"""
    try:
        return load(name).run(ctx)
    except SystemExit as stop:
        if stop.code not in (None, 0):
            sys.stderr.write('%s\n' % stop.code if isinstance(stop.code, str) else 'check: %s stopped\n' % name)
        return stop.code if isinstance(stop.code, int) and stop.code else 1


def run_all(root, verbose):
    ctx = Context(root, verbose)
    names = SHARED + list(ctx.profile.LOCAL)
    failed, worst = [], 0
    for name in names:
        ctx.args = []
        status = run_check(name, ctx)
        if status:
            failed.append(name)
            worst = max(worst, status)
    if failed:
        sys.stderr.write('check: %d of %d checks failed: %s\n' % (len(failed), len(names), ', '.join(failed)))
    else:
        print('check: %d checks passed, %d finding(s) left in the ledger%s'
              % (len(names), sum(sum(c.values()) for c in ctx.counts.values()),
                 '; lower its entries of %s with --lower' % ', '.join(ctx.below) if ctx.below else ''))
    return worst


def rule_counts(root):
    """{rule: {path: count}} of every rule that reads the ledger, and the problems that are no ledger's"""
    ctx = Context(root)
    out, sys.stdout = sys.stdout, open(os.devnull, 'w')
    try:
        for name in SHARED:
            if getattr(load(name), 'LEDGER_RULES', None):
                run_check(name, ctx)
    finally:
        sys.stdout.close()
        sys.stdout = out
    return ctx.counts


def lower(root):
    """every ledger count down to what the tree holds; a count never rises and no entry is added"""
    table, counts, fell = read_ledger(root), rule_counts(root), 0
    for rule in table:
        if rule not in counts:
            sys.stderr.write('check: the ledger names %s, a rule no check has\n' % rule)
            return 1
        for rel in table[rule]:
            now = min(table[rule][rel], counts[rule].get(rel, 0))
            fell += table[rule][rel] - now
            table[rule][rel] = now
    write_ledger(root, table)
    print('check: the ledger fell by %d' % fell)
    return 0


def freeze(root, rule):
    """the findings of a rule that is new to the tree become its ledger entries"""
    table, counts = read_ledger(root), rule_counts(root)
    if rule not in counts:
        sys.stderr.write('check: no rule %s; the rules are %s\n' % (rule, ', '.join(sorted(counts))))
        return 2
    if rule in table:
        sys.stderr.write('check: %s has ledger entries already, and they may only fall (--lower)\n' % rule)
        return 1
    table[rule] = counts[rule]
    write_ledger(root, table)
    print('check: %s: %d finding(s) in %d file(s) entered' % (rule, sum(counts[rule].values()), len(counts[rule])))
    return 0


def folder_files(folder):
    """the files of the shared folder, relative to it; MANIFEST and caches left out"""
    out = []
    for d, dirs, names in os.walk(folder):
        dirs[:] = [x for x in dirs if x != '__pycache__']
        out += [os.path.relpath(os.path.join(d, n), folder).replace(os.sep, '/') for n in names
                if n not in ('MANIFEST', '.DS_Store') and not n.endswith('.pyc')]
    return sorted(out)


def digest(path):
    with open(path, 'rb') as fh:
        return hashlib.sha256(fh.read().replace(b'\r\n', b'\n')).hexdigest()


def manifest_lines(folder):
    return ['%s  %s' % (digest(os.path.join(folder, rel)), rel) for rel in folder_files(folder)]


def master_only(root, what):
    if getattr(load_profile(root), 'MASTER', False):
        return True
    sys.stderr.write('check: %s belongs to the repository with the master copy (SIMPLE); change the check there\n' % what)
    return False


def stamp(root):
    if not master_only(root, '--stamp'):
        return 1
    folder = os.path.join(root, 'scripts', 'house')
    with open(os.path.join(folder, 'MANIFEST'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(manifest_lines(folder)) + '\n')
    print('check: MANIFEST written')
    return 0


def copy_to(root, target):
    if not master_only(root, '--copy-to'):
        return 1
    source, dest = os.path.join(root, 'scripts', 'house'), os.path.join(os.path.abspath(target), 'scripts', 'house')
    if not os.path.isfile(os.path.join(os.path.dirname(dest), 'house_profile.py')):
        sys.stderr.write('check: %s has no scripts/house_profile.py\n' % target)
        return 2
    with open(os.path.join(source, 'MANIFEST'), encoding='utf-8') as fh:
        if fh.read().split('\n')[:-1] != manifest_lines(source):
            sys.stderr.write('check: MANIFEST is out of date; run --stamp first\n')
            return 1
    wanted = folder_files(source) + ['MANIFEST']
    for rel in folder_files(dest) if os.path.isdir(dest) else []:
        if rel not in wanted:
            os.remove(os.path.join(dest, rel))
    for rel in wanted:
        path = os.path.join(dest, rel)
        if not os.path.isdir(os.path.dirname(path)):
            os.makedirs(os.path.dirname(path))
        shutil.copy(os.path.join(source, rel), path)
    print('check: %d files copied to %s' % (len(wanted), dest))
    return 0


def main(argv, default_root=None):
    use_scripts_path()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=default_root or os.path.dirname(SCRIPTS), help='repository root')
    ap.add_argument('--verbose', action='store_true', help='say what a passing check covered')
    ap.add_argument('--list', action='store_true', help='list the checks and exit')
    ap.add_argument('--lower', action='store_true', help='lower the ledger to what the tree still holds')
    ap.add_argument('--freeze', metavar='RULE', help="enter today's findings of a rule new to the ledger")
    ap.add_argument('--stamp', action='store_true', help='write MANIFEST (master copy only)')
    ap.add_argument('--copy-to', metavar='ROOT', help='copy this folder into another checkout (master copy only)')
    ap.add_argument('check', nargs='?', help='a check name, or all')
    ap.add_argument('args', nargs=argparse.REMAINDER, help='arguments of the check')
    a = ap.parse_args(argv)
    root = os.path.abspath(a.root)
    if a.stamp:
        return stamp(root)
    if a.copy_to:
        return copy_to(root, a.copy_to)
    if a.lower:
        return lower(root)
    if a.freeze:
        return freeze(root, a.freeze)
    profile = load_profile(root)
    known = SHARED + list(profile.LOCAL) + list(profile.ON_REQUEST)
    if a.list:
        for name in known:
            print('%-18s %s%s' % (name, load(name).SUMMARY, '  (not in all)' if name in profile.ON_REQUEST else ''))
        return 0
    if not a.check:
        ap.print_usage(sys.stderr)
        return 2
    if a.check not in profile.ON_REQUEST and '--verbose' in a.args:
        a.verbose = True
        a.args = [x for x in a.args if x != '--verbose']
    if a.check == 'all':
        return run_all(root, a.verbose)
    if a.check not in known:
        sys.stderr.write('check: unknown check %s (see --list)\n' % a.check)
        return 2
    return run_check(a.check, Context(root, a.verbose, a.args, profile))


if __name__ == '__main__':
    use_scripts_path()
    from house import check                  # one module object, whatever name it was started under
    sys.exit(check.main(sys.argv[1:]))
