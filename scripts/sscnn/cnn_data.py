#!/usr/bin/env python3
"""The CNN's training data: every class average of every simulated run, with its label, as one array.

Per class (classes with no particles are left out):
  protein_frac   1 - (junk particles / particles), the target of the protein head
  label          0 junk (protein_frac < 0.5); otherwise 1 secondary structure present if the run's map is not low-passed
                 (<entry>_r<k>, and the composition variant <entry>_sub_r<k>), 2 likely protein if it is
                 (<entry>_lp<L>_r<k>, <entry>_pr<L>_r<k>). The secondary
                 structure label is the run's kind, not a measurement: a full-map class whose helices do not show is
                 still labelled 1 (visibility numbers are kept beside it to find these).
  object         the 3D object the run's particles are projections of, for the same-object head: the entry, or
                 <entry>_sub for its composition variant (the map without its smallest chains); the low-passed and
                 phase-randomised runs are the entry's object
  snr_px         the noise per pixel as the SNR of a 150 A particle (runs of any date compare)
  channels       the class average and its even and odd halves, all three scaled by the average's mean and standard
                 deviation inside the box's inscribed circle (normalise(); predict uses the same function)
Written to --out: x.npy (float16, classes x 3 x box x box), meta.tsv (one row per class), info.json.

Real class averages with labels (--labels, a TSV exported from label_cavgs.py's page; repeatable) are added after the
simulated ones. Per labelled class: the image cls of the row's stk and of its halves (<stk>_even.mrc, <stk>_odd.mrc,
which SIMPLE writes beside it), at the pixel size in the stack's header.
  label          secondary_structure: 1; likely_protein: 2; junk: 0. Classes labelled protein (secondary structure
                 unsure) or unsure, and classes not labelled, are left out and counted
  protein_frac   1 for a protein label, 0 for junk
  entry          real:<dataset>, so that cross-validation by entry holds out a whole dataset
  kind           real; run is <dataset>/<run>; object is empty (the 3D object is not known: such classes take no
                 part in the same-object head); the simulation's numbers (snr, visibility, junk kind) are empty or nan
A class labelled twice (two rows with one stk and cls) takes the row with the latest time; rows that disagree are counted.

Usage: python -I cnn_data.py [--set SET_DIR ...] [--labels LABELS.tsv ...] --out DATA_DIR
A SET_DIR is a folder holding runs/ (build_emdb_set.py's --set) or a runs folder itself.
"""
import argparse
import gzip
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ss_trainer as T   # noqa: E402

NAME = re.compile(r'^(?P<entry>.+?)_(?:(?P<kind>lp|pr|sub)(?P<cut>\d*)_)?r(?P<rep>\d+)$')
GROUPS = ('junk', 'secondary_structure', 'likely_protein')
META = ('run', 'entry', 'kind', 'cutoff', 'cls', 'pop', 'njunk', 'protein_frac', 'label', 'junk_kind', 'snr', 'res_A',
        'cnr_helix_12_6', 'cnr_strand_12_6', 'snr_px', 'diam_A', 'object')
REAL_LABELS = {'secondary_structure': 1, 'likely_protein': 2, 'junk': 0}   # label_cavgs.py's labels that are trained on
SNR_REF_DIAM = 150.0      # snr_px: the SNR a 150 A particle would need for the run's noise per pixel (build_sim_set.py)


def normalise(avg, ev, od):
    """The three images scaled together by the average's statistics inside the inscribed circle."""
    n = avg.shape[-1]
    g = np.arange(n) - n // 2
    inner = np.hypot(*np.meshgrid(g, g, indexing='ij')) < n / 2
    m, s = avg[inner].mean(), avg[inner].std()
    s = s if s > 0 else 1.0
    return np.stack([(avg - m) / s, (ev - m) / s, (od - m) / s])


def resample(img, smpd, smpd_out, box_out):
    """An image at smpd_out (Fourier crop or pad to m = floor(n smpd / smpd_out + 1/2) pixels), then cropped or
    padded to box_out. The transforms take their origin at the centre pixel n // 2 (numpy's fftshift convention)
    and the crop or pad keeps it, so the centre stays the centre pixel at every size, odd or even; SIMPLE's
    cavg_cnn_predict computes the same."""
    n = img.shape[-1]
    m = int(np.floor(n * smpd / smpd_out + 0.5))
    if m != n:
        F = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(img)))
        G = np.zeros((m, m), complex)
        if m <= n:
            a = n // 2 - m // 2
            G[:, :] = F[a:a + m, a:a + m]
        else:
            b = m // 2 - n // 2
            G[b:b + n, b:b + n] = F
        img = np.fft.fftshift(np.real(np.fft.ifft2(np.fft.ifftshift(G))))
    n = img.shape[-1]
    out = np.zeros((box_out, box_out))
    if n >= box_out:
        a = n // 2 - box_out // 2
        out[:, :] = img[a:a + box_out, a:a + box_out]
    else:
        b = box_out // 2 - n // 2
        out[b:b + n, b:b + n] = img
    return out


def class_junk_kinds(rdir, ncls):
    """Per class, the most common junk kind among its junk particles ('' if none)."""
    j = json.load(open(os.path.join(rdir, 'junk.json')))
    nprot, kinds = j['nprot'], j['kinds']
    cls_re = re.compile(r'(?:^| )class=(\S+)')
    counts = [dict() for _ in range(ncls + 1)]
    with gzip.open(os.path.join(rdir, 'ptcl2D.txt.gz'), 'rt') as f:
        for i, line in enumerate(f):
            if i < nprot:
                continue
            m = cls_re.search(line)
            c = int(float(m.group(1))) if m else 0
            if 1 <= c <= ncls and i - nprot < len(kinds):
                k = kinds[i - nprot]
                counts[c][k] = counts[c].get(k, 0) + 1
    return [max(d, key=d.get) if d else '' for d in counts]


def runs_in(path):
    rd = os.path.join(path, 'runs') if os.path.isdir(os.path.join(path, 'runs')) else path
    return [os.path.join(rd, d) for d in sorted(os.listdir(rd)) if os.path.exists(os.path.join(rd, d, 'run.json'))]


def real_classes(paths, a):
    """The labelled real classes of the label tables paths: their images (as the simulated ones) and meta rows."""
    best, nrows, differ = {}, 0, 0
    for p in paths:
        tab = [l.rstrip('\n').split('\t') for l in open(p) if l.strip()]
        need = {'dataset', 'run', 'stk', 'cls', 'pop', 'label'} - set(tab[0])
        if need:
            raise SystemExit(f'{p}: no column {", ".join(sorted(need))}: not an export of label_cavgs.py')
        for r in tab[1:]:
            d = dict(zip(tab[0], r))
            nrows += 1
            key = (os.path.abspath(d['stk']), int(d['cls']))
            old = best.get(key)
            if old is not None and old['label'] != d['label']:
                differ += 1
            if old is None or d.get('time', '') >= old.get('time', ''):
                best[key] = d
    left = {}
    for d in best.values():
        if d['label'] not in REAL_LABELS:
            left[d['label'] or 'not labelled'] = left.get(d['label'] or 'not labelled', 0) + 1
    xs, rows, by_stk = [], [], {}
    for (stk, c), d in sorted(best.items()):
        if d['label'] in REAL_LABELS and int(d['pop']) > 0:
            by_stk.setdefault(stk, []).append((c, d))
        elif d['label'] in REAL_LABELS:
            left['without particles'] = left.get('without particles', 0) + 1
    for stk, cls in by_stk.items():
        root = os.path.splitext(stk)[0]
        files = [stk, root + '_even.mrc', root + '_odd.mrc']
        for f in files:
            if not os.path.exists(f):
                raise SystemExit(f'{f} does not exist: the labelled class averages and their halves must still be where '
                                 f'they were labelled (stk in the label table)')
        ims, smpds = zip(*[T.read_mrc(f)[:2] for f in files])
        if not smpds[0] > 0 or len({im.shape for im in ims}) != 1:
            raise SystemExit(f'{stk}: no pixel size in its header, or its halves have another size')
        for c, d in cls:
            if c > len(ims[0]):
                raise SystemExit(f'{stk}: class {c} labelled, {len(ims[0])} images')
            chans = [im[c - 1].astype(np.float64) for im in ims]
            if abs(smpds[0] - a.smpd) > 1e-3 or chans[0].shape[-1] != a.box:
                chans = [resample(im, smpds[0], a.smpd, a.box) for im in chans]
            xs.append(normalise(*chans).astype(np.float16))
            lab = REAL_LABELS[d['label']]
            rows.append((f'{d["dataset"]}/{d["run"]}', 'real:' + d['dataset'], 'real', '', c, int(d['pop']), '', float(lab > 0), lab,
                         '', '', d.get('res', ''), 'nan', 'nan', '', '', ''))
        print(f'{stk}: {len(cls)} labelled classes at {smpds[0]:.3f} A, box {ims[0].shape[-1]}')
    print(f'real classes: {len(rows)} of the {len(best)} classes in {nrows} rows of {len(paths)} tables'
          + (f'; left out: {", ".join(f"{v} {k}" for k, v in sorted(left.items()))}' if left else '')
          + (f'; {differ} rows disagree with another row of their class (the latest taken)' if differ else ''))
    return xs, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--set', action='append', default=[])
    ap.add_argument('--labels', action='append', default=[], help='labels of real class averages (label_cavgs.py); repeatable')
    ap.add_argument('--out', required=True)
    ap.add_argument('--box', type=int, default=160, help='box of the CNN input (pixels) {160}')
    ap.add_argument('--smpd', type=float, default=2.0, help='pixel size of the CNN input (A) {2.0}')
    a = ap.parse_args()
    if not a.set and not a.labels:
        ap.error('give --set, --labels or both')
    os.makedirs(a.out, exist_ok=True)
    runs = [(os.path.basename(os.path.abspath(s)), r) for s in a.set for r in runs_in(os.path.abspath(s))]
    names = [os.path.basename(r) for _, r in runs]
    xs, rows = [], []
    for sname, rdir in runs:
        base = os.path.basename(rdir)
        name = base if names.count(base) == 1 else f'{sname}:{base}'   # a name in two sets carries its set's
        mt = NAME.match(base)
        if not mt:
            print(f'{name}: name not understood, skipped')
            continue
        info = json.load(open(os.path.join(rdir, 'run.json')))
        ims = [T.read_mrc(os.path.join(rdir, f))[0] for f in ('cavgs.mrc', 'cavgs_even.mrc', 'cavgs_odd.mrc')]
        smpd = info['smpd']
        tab = [l.rstrip('\n').split('\t') for l in open(os.path.join(rdir, 'classes.tsv'))]
        hdr = tab[0]
        jk = class_junk_kinds(rdir, len(ims[0]))
        kind = mt.group('kind') or 'map'
        snr_px = info.get('snr_sim', info['snr']) * (SNR_REF_DIAM / info['diam']) ** 4   # runs before 2026-11-19 included
        nkept = 0
        for c in tab[1:]:
            d = dict(zip(hdr, c))
            i = int(d['class']) - 1
            pop, nj = int(d['pop']), int(d['njunk'])
            if pop == 0:
                continue
            chans = [im[i].astype(np.float64) for im in ims]
            if abs(smpd - a.smpd) > 1e-3 or chans[0].shape[-1] != a.box:
                chans = [resample(im, smpd, a.smpd, a.box) for im in chans]
            xs.append(normalise(*chans).astype(np.float16))
            pf = 1.0 - nj / pop
            label = 0 if pf < 0.5 else (1 if kind in ('map', 'sub') else 2)
            rows.append((name, mt.group('entry'), kind, mt.group('cut') or '', i + 1, pop, nj, round(pf, 4), label,
                         jk[i + 1] if nj else '', info['snr'], d['res_A'], d['cnr_helix_12_6'], d['cnr_strand_12_6'],
                         round(snr_px, 7), round(info['diam'], 1), mt.group('entry') + ('_sub' if kind == 'sub' else '')))
            nkept += 1
        print(f'{name}: {nkept} classes')
    nsim = len(rows)
    if a.labels:
        rx, rr = real_classes(a.labels, a)
        xs, rows = xs + rx, rows + rr
    if not rows:
        raise SystemExit('no classes')
    x = np.stack(xs)
    np.save(os.path.join(a.out, 'x.npy'), x)
    with open(os.path.join(a.out, 'meta.tsv'), 'w') as f:
        f.write('\t'.join(META) + '\n')
        for r in rows:
            f.write('\t'.join(str(v) for v in r) + '\n')
    lab = np.array([r[8] for r in rows])
    counts = {g: int((lab == k).sum()) for k, g in enumerate(GROUPS)}
    json.dump({'box': a.box, 'smpd': a.smpd, 'channels': ['average', 'even', 'odd'], 'groups': GROUPS, 'counts': counts,
               'entries': sorted({r[1] for r in rows}), 'runs': len(runs), 'sets': [os.path.abspath(s) for s in a.set],
               'labels': [os.path.abspath(p) for p in a.labels], 'real_classes': len(rows) - nsim,
               'real_datasets': sorted({r[1] for r in rows[nsim:]}),
               'objects': sorted({r[16] for r in rows if r[16]}),
               'label_rule': 'junk: protein_frac < 0.5; else secondary structure if the run map is not low-passed '
                             '(the map or its composition variant), likely protein if it is (lp or pr)'
                             + ('; real classes: as labelled by hand' if len(rows) > nsim else '')},
              open(os.path.join(a.out, 'info.json'), 'w'), indent=1)
    print(f'{len(rows)} classes ({len(rows) - nsim} real) from {len(runs)} simulated runs, {len({r[1] for r in rows})} entries: '
          + ', '.join(f'{v} {k}' for k, v in counts.items()) + f'; {x.nbytes / 1e6:.0f} MB')


if __name__ == '__main__':
    main()
