"""house_copy -- scripts/house/ is the copy its MANIFEST describes.

The folder is the same in SIMPLE, XEMA and mlx-fortran. MANIFEST lists the SHA-256 of each file (line ends
counted as LF), written by scripts/house/check.py --stamp in the repository that holds the master copy. A file
changed, added or removed without it fails. That the master copy has moved on is seen only where it is checked
out beside this repository: the check names it and passes.
"""
import os

from house.check import folder_files, manifest_lines

NAME = 'house_copy'
SUMMARY = 'scripts/house/ is unchanged since it was stamped in the repository that holds the master copy'


def run(ctx):
    folder = os.path.join(ctx.root, 'scripts', 'house')
    path = os.path.join(folder, 'MANIFEST')
    if not os.path.isfile(path):
        print('house_copy: scripts/house/MANIFEST is missing')
        return 2
    with open(path, encoding='utf-8') as fh:
        wanted = dict(reversed(line.split(None, 1)) for line in fh.read().split('\n') if line.strip())
    held = dict(reversed(line.split(None, 1)) for line in manifest_lines(folder))
    bad = sorted(rel for rel in set(wanted) | set(held) if wanted.get(rel) != held.get(rel))
    if bad:
        for rel in bad:
            print('scripts/house/%s: %s' % (rel, 'not in MANIFEST' if rel not in wanted else
                                            'missing' if rel not in held else 'changed'))
        if getattr(ctx.profile, 'MASTER', False):
            print('house_copy: run scripts/house/check.py --stamp, then --copy-to the other checkouts')
        else:
            print('house_copy: this folder is a copy; make the change in SIMPLE, stamp it and copy it here')
        return 1
    master = os.path.join(os.path.dirname(ctx.root), ctx.profile.MASTER_NAME, 'scripts', 'house')
    if not getattr(ctx.profile, 'MASTER', False) and os.path.isfile(os.path.join(master, 'MANIFEST')):
        with open(os.path.join(master, 'MANIFEST'), encoding='utf-8') as fh:
            if fh.read() != open(path, encoding='utf-8').read():
                print('house_copy: the master copy in %s differs; copy it here with its --copy-to' % master)
    if ctx.verbose:
        print('house_copy: %d files as stamped' % len(folder_files(folder)))
    return 0
