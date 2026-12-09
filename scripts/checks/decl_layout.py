"""decl_layout -- check aligned declarations and imports and the spacing before inline comments.

The rule and its formatter are documented in skill simple-fortran-style.
"""
import os

from align_fortran_decls import reformat
from fsrc import tracked_fortran_files

NAME = 'decl_layout'
SUMMARY = 'declarations, imports and trailing comments follow the layout rule (fix: scripts/align_fortran_decls.py)'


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
        print('decl_layout: declarations, imports and trailing comments match the formatter')
    return 0
