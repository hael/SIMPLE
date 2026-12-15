#!/usr/bin/env python3
"""check_coverage.py <run dir | stage dir>...: the coverage and route checks of the mixed-lanes patch.

From the patch's records in each solve3D stage directory (COVERAGE_ITER<i>_PART<p>.txt, part 0 the master's sample, and
the parts' REFINE3D BENCH records), for every iteration with part records:
  - every part 1..nparts left exactly one record, and one BENCH record;
  - the parts' ranges [fromp, top] cover 1..nptcls once: no gap, no overlap;
  - each part's particles lie in its range, and no particle is matched twice (within a part or across parts);
  - with the master's record: the parts' particles are exactly the master's sample (no gap, no extra), each in the
    half (eo) the master assigned;
  - each part's route is its lane kind's: a GPU lane's part on the GPU route (or a pass without a GPU form), a CPU
    lane's on the CPU route.
Exit 1 on any failure, printing each; 0 with a summary otherwise."""
import glob, os, re, sys
from collections import defaultdict

def recs(f):
    out = []; cur = None
    for l in open(f, errors='replace'):
        if l.startswith('*** BENCHMARK RECORD'): cur = {}; out.append(cur); continue
        if ':' in l and cur is not None:
            k, v = l.split(':', 1); cur.setdefault(k.strip(), v.strip())
    return out

def read_cov(f):
    with open(f) as h:
        head = h.readline().split()
        it, part, fromp, top, n = map(int, head[-5:])
        rows = [tuple(map(int, l.split())) for l in h if l.strip()]
    return dict(iter=it, part=part, fromp=fromp, top=top, n=n, rows=rows)

def check_stage(d, errs, summary):
    cov = defaultdict(dict)
    for f in glob.glob(os.path.join(d, 'COVERAGE_ITER*_PART*.txt')):
        c = read_cov(f)
        cov[c['iter']][c['part']] = c
    bench = defaultdict(lambda: defaultdict(list))
    for f in glob.glob(os.path.join(d, 'BENCH', 'REFINE3D_BENCH_PART*.txt')):
        for r in recs(f):
            try: bench[int(r['record iteration'])][int(r['record partition'])].append(r)
            except (KeyError, ValueError): pass
    nit = 0; nroute = Counter()
    for it in sorted(cov):
        parts = {p: c for p, c in cov[it].items() if p > 0}
        if not parts: continue
        nit += 1
        tag = '%s iter %d' % (os.path.basename(d), it)
        nparts = None
        for p in parts:
            for r in bench[it].get(p, []):
                nparts = int(r.get('match3D nparts', 0)) or nparts
        if nparts is None: nparts = max(parts)
        missing = [p for p in range(1, nparts + 1) if p not in parts]
        if missing: errs.append('%s: no record of parts %s' % (tag, missing))
        for p in range(1, nparts + 1):
            nb = len(bench[it].get(p, []))
            if nb != 1: errs.append('%s: part %d has %d BENCH records, not 1' % (tag, p, nb))
        # ranges
        rng = sorted((c['fromp'], c['top'], p) for p, c in parts.items())
        nptcls = cov[it][0]['top'] if 0 in cov[it] else rng[-1][1]
        expect = 1
        for a, b, p in rng:
            if a > expect: errs.append('%s: rows %d-%d in no part (gap before part %d)' % (tag, expect, a - 1, p))
            if a < expect: errs.append('%s: rows %d-%d in two parts (part %d overlaps)' % (tag, a, expect - 1, p))
            expect = max(expect, b + 1)
        if expect <= nptcls: errs.append('%s: rows %d-%d in no part (gap at the end)' % (tag, expect, nptcls))
        # particles
        seen = {}
        for p, c in parts.items():
            if len(c['rows']) != c['n']: errs.append('%s: part %d record holds %d of %d rows' % (tag, p, len(c['rows']), c['n']))
            for pind, eo in c['rows']:
                if not (c['fromp'] <= pind <= c['top']):
                    errs.append('%s: part %d matched particle %d outside its range %d-%d' % (tag, p, pind, c['fromp'], c['top']))
                if pind in seen:
                    errs.append('%s: particle %d matched twice (parts %d and %d)' % (tag, pind, seen[pind][0], p))
                seen[pind] = (p, eo)
        if 0 in cov[it]:
            master = {pind: eo for pind, eo in cov[it][0]['rows']}
            gap = sorted(set(master) - set(seen)); extra = sorted(set(seen) - set(master))
            if gap: errs.append('%s: %d sampled particles matched by no part, first %s' % (tag, len(gap), gap[:5]))
            if extra: errs.append('%s: %d particles matched outside the sample, first %s' % (tag, len(extra), extra[:5]))
            wrong = [pind for pind in master if pind in seen and seen[pind][1] != master[pind]]
            if wrong: errs.append('%s: %d particles in the wrong half, first %s' % (tag, len(wrong), wrong[:5]))
        # routes by lane kind
        for p in parts:
            for r in bench[it].get(p, []):
                kind = r.get('match3D lane kind'); route = r.get('match3D compute route', '')
                if kind is None:
                    errs.append('%s: part %d BENCH record has no lane kind' % (tag, p)); continue
                ok = (kind == 'CPU' and route.startswith('CPU') and 'has no GPU route' not in route) or \
                     (kind == 'CPU' and route.startswith('CPU (mlx=no')) or \
                     (kind == 'GPU' and (route.startswith('GPU') or 'has no GPU route' in route))
                if not ok: errs.append('%s: part %d on lane kind %s took route "%s"' % (tag, p, kind, route))
                nroute[(kind, route.split(' (')[0])] += 1
    summary.append('%s: %d iterations checked; lane kind/route counts %s' % (d, nit, dict(nroute)))

from collections import Counter
def main():
    errs = []; summary = []
    for a in sys.argv[1:]:
        stages = sorted(glob.glob(os.path.join(a, '*_solve3D'))) or [a]
        for d in stages: check_stage(d, errs, summary)
    for s in summary: print(s)
    if errs:
        for e in errs[:50]: print('FAIL', e)
        print('COVERAGE FAILED: %d problems' % len(errs)); sys.exit(1)
    print('COVERAGE OK'); sys.exit(0)

if __name__ == '__main__':
    main()
