"""final_rec_cleanup -- exercise the solve3D cleanup allowlist on a disposable particle-final set.

The set of doc/policies/3D/final_delivery_policy.md survives byte for byte; names it retired and replay
scratch are removed. Argument: the cleaner (default: scripts/tools/clean_solve3D_dirs.sh).
"""
import hashlib
import subprocess
import tempfile
from pathlib import Path

NAME = 'final_rec_cleanup'
SUMMARY = 'the solve3D cleanup keeps the final set and removes retired names and scratch'

# state 01 with a usable mask, postprocess=yes and an NU display; state 02 without a usable mask
FULL_SET = ['.mrc', '_even.mrc', '_odd.mrc', '_mask.mrc', '_fsc.tsv', '_pproc_unmasked.mrc', '_pproc.mrc',
            '_pproc_mirr.mrc', '_pproc_nu_unmasked.mrc', '_pproc_nu.mrc', '_pproc_nu_mirr.mrc', '_nu_locres.mrc']
NO_MASK_SET = ['.mrc', '_even.mrc', '_odd.mrc', '_fsc.tsv', '_pproc_unmasked.mrc']
RETIRED = ['_even_unfil.mrc', '_odd_unfil.mrc', '_automsk_even_unfil.mrc', '_raw_lp.mrc', '_support.txt']


def check_cleanup(cleaner):
    with tempfile.TemporaryDirectory(prefix='simple-final-cleanup-') as tmp:
        run = Path(tmp) / '1_solve3D'
        run.mkdir()
        kept = {}
        for state, suffixes in [('01', FULL_SET), ('02', NO_MASK_SET)]:
            stem = 'rec_final_state' + state
            for suffix in suffixes:
                path = run / (stem + suffix)
                if suffix == '_fsc.tsv':
                    mask = stem + '_mask.mrc' if '_mask.mrc' in suffixes else 'none'
                    path.write_text('# state={}\n# even={}_even.mrc\n# odd={}_odd.mrc\n# mask={}\n'.format(
                        int(state), stem, stem, mask))
                else:
                    path.write_bytes(path.name.encode('ascii'))
                kept[path.name] = hashlib.sha256(path.read_bytes()).digest()
        planted = ['rec_final_state01' + suffix for suffix in RETIRED] + ['recvol_state01_final_even.raw']
        for name in planted:
            (run / name).touch()
        dry = subprocess.check_output(['bash', str(cleaner)], cwd=tmp, universal_newlines=True)
        listed = sorted(s[len('would remove: 1_solve3D/'):] for s in dry.splitlines() if s.startswith('would remove:'))
        if listed != sorted(planted):
            raise ValueError('dry run removes {}, expected {}'.format(listed, sorted(planted)))
        subprocess.check_call(['bash', str(cleaner), '-x'], cwd=tmp, stdout=subprocess.DEVNULL)
        survivors = [name for name in planted if (run / name).exists()]
        if survivors:
            raise ValueError('retired names or scratch survived cleanup: {}'.format(survivors))
        for name, digest in kept.items():
            path = run / name
            if not path.is_file() or hashlib.sha256(path.read_bytes()).digest() != digest:
                raise ValueError('cleanup damaged the final set: ' + name)
    print('Final reconstruction cleanup passed: the set kept, retired names and scratch removed.')


def run(ctx):
    default = Path(ctx.root) / 'scripts' / 'tools' / 'clean_solve3D_dirs.sh'
    try:
        check_cleanup(Path(ctx.args[0]) if ctx.args else default)
    except (ValueError, subprocess.CalledProcessError, OSError) as err:
        print('final_rec_cleanup: %s' % err)
        return 1
    return 0
