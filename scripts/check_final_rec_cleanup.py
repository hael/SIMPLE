"""Exercise the solve3D cleanup allowlist on two disposable final half-map sets."""
import hashlib
import subprocess
import tempfile
from pathlib import Path


def check_cleanup():
    cleaner = Path(__file__).resolve().with_name('clean_solve3D_dirs.sh')
    with tempfile.TemporaryDirectory(prefix='simple-final-cleanup-') as tmp:
        run = Path(tmp) / '1_solve3D'
        run.mkdir()
        reports = []
        for state, auto, extra_mask in [('01', '', False), ('02', '_automsk', True)]:
            stem = 'rec_final_state' + state
            fields = {label + '_' + half: stem + pair + '_' + half + '_unfil.mrc'
                      for label, pair in [('fullbox', '_fullbox'), ('automsk', auto)]
                      for half in ('even', 'odd')}
            mask = stem + '_fsc_density_mask.mrc'
            fields['density_mask'] = mask
            if extra_mask:
                fields['automsk_window'] = stem + '_automsk_window.mrc'
            for name in fields.values():
                (run / name).write_bytes(name.encode('ascii'))
            report = run / (stem + '_fsc.tsv')
            header = ''.join('# {}={}\n'.format(key, name) for key, name in fields.items())
            report.write_text(header + 'frequency_A^-1\tresolution_A\tfullbox_unmasked\tfullbox_density_masked_uncorrected\tautomsk\n')
            reports.append((report, fields, hashlib.sha256((run / mask).read_bytes()).digest()))
        scratch = run / 'recvol_state01_final_even.raw'
        scratch.touch()
        dry = subprocess.check_output(['bash', str(cleaner)], cwd=tmp, universal_newlines=True)
        if [s for s in dry.splitlines() if s.startswith('would remove:')] != ['would remove: 1_solve3D/' + scratch.name]:
            raise ValueError('unexpected dry-run removal list: ' + dry)
        subprocess.check_call(['bash', str(cleaner), '-x'], cwd=tmp)
        if scratch.exists():
            raise ValueError('raw replay scratch survived cleanup')
        for report, expected, digest in reports:
            fields = dict(line[2:].split('=', 1) for line in report.read_text().splitlines() if line.startswith('# '))
            if fields != expected or not all((report.parent / name).is_file() for name in fields.values()):
                raise ValueError('cleanup damaged a final half-map set')
            if hashlib.sha256((report.parent / fields['density_mask']).read_bytes()).digest() != digest:
                raise ValueError('cleanup changed the density mask')
    print('Final reconstruction cleanup passed for both automsk pair names.')


if __name__ == '__main__':
    check_cleanup()
