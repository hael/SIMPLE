"""decl_layout -- procedure and derived-type declaration blocks follow the layout rule.

The rule and its tool are in skill simple-fortran-style (scripts/align_fortran_decls.py); this
check lists the tracked sources the tool would change. Fix with `scripts/align_fortran_decls.py`.
"""
import os

from align_fortran_decls import reformat
from fsrc import tracked_fortran_files

NAME = 'decl_layout'
SUMMARY = 'declaration blocks follow the layout rule (fix: scripts/align_fortran_decls.py)'


def run(ctx):
    bad = []
    for rel in tracked_fortran_files(ctx.root):
        with open(os.path.join(ctx.root, rel), encoding='utf-8', errors='surrogateescape', newline='') as fh:
            text = fh.read()
        if reformat(text) != text:
            bad.append(rel)
    if bad:
        print('decl_layout: %d file(s) break the declaration layout rule; run scripts/align_fortran_decls.py on them:'
              % len(bad))
        for rel in bad[:40]:
            print('   ' + rel)
        if len(bad) > 40:
            print('   ... and %d more' % (len(bad) - 40))
        return 1
    if ctx.verbose:
        print('decl_layout: declaration blocks follow the layout rule')
    return 0
