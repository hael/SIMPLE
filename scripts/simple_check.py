#!/usr/bin/env python3
"""simple_check.py -- the static checks of the source tree, behind one entry point.

    scripts/simple_check.py [--root ROOT] [--verbose] <check> [check arguments]
    scripts/simple_check.py [--root ROOT] [--verbose] all
    scripts/simple_check.py --list

`all` runs every check of the fast gate (scripts/run_fast_gate.sh) in order, goes on after a
failure so one run reports everything, and exits with the worst status. A check prints what it
found and returns 0 (consistent), 1 (a problem found) or 2 (a source it reads is missing).
A check is a module of scripts/checks/ with NAME, SUMMARY and run(ctx); the helpers they share
are in scripts/fsrc.py. Python 3.6, standard library only.
"""
import argparse
import importlib
import os
import sys

# the fast gate's checks, in the order it runs them
GATE = ['test_registry', 'descr', 'flex_dag', 'guide_imports', 'omp_allocatable', 'final_rec_cleanup',
        'cli_chain', 'submodule_linkage', 'import_tiers', 'mlx_seam', 'decl_layout', 'comment_refs', 'optional_last']
# run on request: ctest_budget reads a ctest log, so it is not a check of the tree
OTHER = ['ctest_budget']


class Context(object):
    def __init__(self, root, verbose, args):
        self.root, self.verbose, self.args = root, verbose, args


def load(name):
    return importlib.import_module('checks.' + name)


def run_check(name, ctx):
    """a check's status; a check that stops with SystemExit (an unreadable input) is a failure, not an abort"""
    try:
        return load(name).run(ctx)
    except SystemExit as stop:
        if stop.code not in (None, 0):
            sys.stderr.write('%s\n' % stop.code if isinstance(stop.code, str) else 'simple_check: %s stopped\n' % name)
        return stop.code if isinstance(stop.code, int) and stop.code else 1


def main(argv):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=os.path.abspath(os.path.join(here, '..')), help='repository root')
    ap.add_argument('--verbose', action='store_true', help='say what a passing check covered')
    ap.add_argument('--list', action='store_true', help='list the checks and exit')
    ap.add_argument('check', nargs='?', help='a check name, or all')
    ap.add_argument('args', nargs=argparse.REMAINDER, help='arguments of the check')
    a = ap.parse_args(argv)
    if a.list:
        for name in GATE + OTHER:
            print('%-18s %s%s' % (name, load(name).SUMMARY, '' if name in GATE else '  (not in all)'))
        return 0
    if not a.check:
        ap.print_usage(sys.stderr)
        return 2
    root = os.path.abspath(a.root)
    if a.check != 'ctest_budget' and '--verbose' in a.args:
        a.verbose = True
        a.args = [x for x in a.args if x != '--verbose']
    if a.check == 'all':
        failed, worst = [], 0
        for name in GATE:
            status = run_check(name, Context(root, a.verbose, []))
            if status:
                failed.append(name)
                worst = max(worst, status)
        if failed:
            sys.stderr.write('simple_check: %d of %d checks failed: %s\n' % (len(failed), len(GATE), ', '.join(failed)))
        return worst
    if a.check not in GATE + OTHER:
        sys.stderr.write('simple_check: unknown check %s (see --list)\n' % a.check)
        return 2
    return run_check(a.check, Context(root, a.verbose, a.args))


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
