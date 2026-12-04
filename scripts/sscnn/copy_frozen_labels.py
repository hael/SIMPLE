#!/usr/bin/env python3
"""Labels given to the frozen references of a particle_sieving_2 run, copied to the class averages of its frozen
rounds, for the class-average CNN's training (cnn_data.py --labels).

Once particle_sieving_2 freezes its references, a round assigns its new particles to them and keeps them, so class
k is the same class in every frozen round, and round_<nn>_cavgs/cavgs_round_particles.mrc holds the averages of
that round's own particles in those classes. One labelling of the frozen references therefore labels them all.

  python3 copy_frozen_labels.py LABELS.tsv --out LABELS_ALL.tsv [--min-pop 50] [--simple SIMPLE_BUILD]

LABELS.tsv is an export of label_cavgs.py's page. For every particle_sieving_2 run it has labelled classes of, the
labels of the frozen references are copied to each round_<nn>_cavgs project of the run: a row per class with the
round's own population and resolution, the label of class k, and the labelled rows' dataset (so that the training's
cross-validation holds out the run's stacks together). The output holds the input's rows, then the copies.
  - The labelled stack must be the frozen references: the class averages of the last round before the first
    round_<nn>_cavgs (round_<nn-1>/cavgs_iter*.mrc), or a round_<nn>_cavgs stack itself. Labels of any other stack
    of the run (the seed, an earlier round) are of other classes, and stop the script.
  - A class of fewer than --min-pop particles in a round is not copied: its average shows too little for the label
    of the reference to describe it. Classes without a label are not copied either.
  - A stack that has labels of its own in LABELS.tsv gets no copies.
The label is the reference's, not a judgement of the round's average: a class labelled secondary structure may not
show any in a round with few particles. Standard library only; SIMPLE reads the projects.
"""
import argparse
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import label_cavgs as LC   # noqa: E402

FROZEN = re.compile(r'^round_(\d+)_cavgs$')
ROUND = re.compile(r'^round_(\d+)$')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('labels')
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-pop', type=int, default=50, help='particles a round\'s class needs to take the label {50}')
    ap.add_argument('--simple', help='SIMPLE build or install folder {$SIMPLE_PATH, else the one holding this script}')
    a = ap.parse_args()
    sp = LC.MS.find_simple(a.simple)
    exe, env = os.path.join(sp, 'bin', 'simple_exec'), dict(os.environ, SIMPLE_PATH=sp)
    tab = [l.rstrip('\n').split('\t') for l in open(a.labels) if l.strip()]
    cols = tab[0]
    rows = [dict(zip(cols, r)) for r in tab[1:]]
    by_stk = {}
    for d in rows:
        by_stk.setdefault(os.path.abspath(d['stk']), []).append(d)
    runs = {}                                        # sieve folder -> its labelled stacks
    for stk in by_stk:
        step = os.path.basename(os.path.dirname(stk))
        if FROZEN.match(step) or ROUND.match(step) or step == 'seed':
            runs.setdefault(os.path.dirname(os.path.dirname(stk)), []).append(stk)
    out, ncopy = [dict(d) for d in rows], 0
    for sieve, stks in sorted(runs.items()):
        frozen = sorted((int(FROZEN.match(os.path.basename(p)).group(1)), p) for p in glob.glob(os.path.join(sieve, 'round_*_cavgs'))
                        if FROZEN.match(os.path.basename(p)))
        if not frozen:
            print(f'{sieve}: no frozen round (round_<nn>_cavgs), nothing copied')
            continue
        last = f'round_{frozen[0][0] - 1:02d}'       # the round whose class averages are the frozen references
        src = []
        for stk in stks:
            step = os.path.basename(os.path.dirname(stk))
            if step == last or FROZEN.match(step):
                src.append(stk)
            else:
                raise SystemExit(f'{stk}: labelled, but its classes are not the frozen references of {sieve} (those are '
                                 f'{last}\'s class averages, kept from round {frozen[0][0]} on). Take its rows out to copy the rest.')
        label = {}                                   # class -> the labelled row; the references' own before a round's
        for stk in sorted(src, key=lambda s: os.path.basename(os.path.dirname(s)) != last):
            for d in by_stk[stk]:
                if d['label']:
                    label.setdefault(int(d['cls']), d)
        for n, folder in frozen:
            projs = glob.glob(os.path.join(folder, '*.simple'))
            if len(projs) != 1:
                raise SystemExit(f'{folder}: expected one project, found {len(projs)}')
            stk = LC.cavgs_of(exe, env, projs[0])
            if stk in by_stk:
                print(f'{stk}: has labels of its own, no copies')
                continue
            for f in (stk, stk[:-4] + '_even.mrc', stk[:-4] + '_odd.mrc'):
                if not os.path.exists(f):
                    raise SystemExit(f'{f} does not exist')
            took, small = 0, 0
            for r in LC.MS.records(exe, env, projs[0], 'cls2D', folder):
                c, pop = int(float(r['class'])), int(float(r.get('pop', 0)))
                if c not in label:
                    continue
                if pop < a.min_pop:
                    small += 1
                    continue
                d = label[c]
                res = LC.res_of(r)
                new = dict(d, run=os.path.join(os.path.basename(os.path.dirname(sieve)), os.path.basename(folder)), stk=stk,
                           source=f'copied from {d["stk"]}', cls=str(c), pop=str(pop), res='' if res is None else str(res))
                if 'cnn_group' in new:
                    new['cnn_group'] = ''            # the CNN's call was of the reference
                out.append(new)
                took += 1
            ncopy += took
            print(f'{stk}: {took} labels copied, {small} classes of fewer than {a.min_pop} particles left out')
    with open(a.out, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for d in out:
            f.write('\t'.join(d.get(c, '') for c in cols) + '\n')
    print(f'{a.out}: {len(rows)} rows as given and {ncopy} copies')


if __name__ == '__main__':
    main()
