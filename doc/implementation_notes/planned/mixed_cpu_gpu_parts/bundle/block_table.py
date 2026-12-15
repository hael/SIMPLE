#!/usr/bin/env python3
"""block_table.py <run dir>...: one row a solve3D run of the mixed_m5 block, from its BENCH records, logs and memory CSVs.

Dense iterations are those whose REFINE3D_STRATEGY record has refine mode prob. Per run:
  ndns, med_dns, sum_dns     dense iterations: count, median and summed iteration wall (strategy total time, s)
  nall, sum_all              every refine3D iteration: count, summed wall
  wall                       solve3D's elapsed wall (/usr/bin/time)
  rate                       median over dense iterations of (sampled particles matched in the pass / iteration wall)
  rate/thr                   rate / (parts running at once x threads a part); parts at once = min(ncunits, nparts)
  fill_max                   median over dense iterations of the slowest part's table fill (s)
  dev_sum                    median over dense iterations of the device-call seconds summed over parts
                             (tile submits + collects + joint screen submits + collects)
  beside                     the same for 'fill device lane beside searches' (device seconds overlapping searches)
  dbusy                      median over dense iterations of the parts' device waits ('GPU device wait (s)': the
                             seconds inside the library's evaluations) summed over parts, over the slowest part's
                             table fill: the share of the fill the device worked, or was queued for. Near 1 or
                             above, the device is the limit; nan for records written before the line existed
  acc_set, raw_wr            median over dense iterations of the slowest part's accumulator set-up and partial write
  m_read, m_sum, m_bytes     median over dense iterations of the master's raw read (s), raw summation (s), bytes read
  rss_part                   largest part peak RSS (GB, 1e9 B)
  node_pk                    the master's sampled node peak at finish (GB), whole machine
  gpu_pk                     largest part MLX allocator peak (GB)
  rec_acc, asm (--detail)    slowest part's accumulation, the master's assembly total (median dense, s)
  busy (--detail)            busy core-seconds per core kind over the run (corebusy.txt)
  fsc                        final FSC 0.143 (A), last '>>> FINAL FSC CHECK' line, direct FSC
  routes                     routes of the dense parts' records (count)
  budget                     distinct GPU budget lines of the dense parts
With --detail: per stage, refine modes, iterations, the POSES INSERTED and INSERTION CONE lines (the master prints the cone only at topk > 1 without
cont_view) and the plane
eligibility (decision 12: no insertion extras, one state, no state weight set)."""
import glob, os, re, statistics, sys
from collections import defaultdict, Counter

def recs(f):
    out = []; cur = None
    for l in open(f, errors='replace'):
        if l.startswith('*** BENCHMARK RECORD'):
            cur = {}; out.append(cur); continue
        if ':' in l and cur is not None:
            k, v = l.split(':', 1); cur.setdefault(k.strip(), v.strip())
    return out

def fnum(r, k, default=0.0):
    try: return float(r.get(k, default))
    except ValueError: return default

def med(v): return statistics.median(v) if v else float('nan')

def analyse(d, detail=False):
    bdirs = sorted(glob.glob(os.path.join(d, '*_solve3D', 'BENCH')))
    if not bdirs: return None
    B = bdirs[-1]
    strat = recs(os.path.join(B, 'REFINE3D_STRATEGY_BENCH.txt')) if os.path.exists(os.path.join(B, 'REFINE3D_STRATEGY_BENCH.txt')) else []
    dense_it = {int(r['record iteration']): fnum(r, 'refine3D total time') for r in strat if r.get('refine3D refine mode') == 'prob'}
    all_w = [fnum(r, 'refine3D total time') for r in strat if 'refine3D total time' in r]
    mode_it = {int(r['record iteration']): r.get('refine3D refine mode') for r in strat}
    strat_it = {int(r['record iteration']): r for r in strat if r.get('refine3D refine mode') == 'prob'}
    parts = defaultdict(list)   # iteration -> part records
    for f in glob.glob(os.path.join(B, 'REFINE3D_BENCH_PART*.txt')):
        for r in recs(f): parts[int(r.get('record iteration', 0))].append(r)
    rec3d = defaultdict(list)
    for f in glob.glob(os.path.join(B, 'REC3D_BENCH_PART*.txt')):
        for r in recs(f): rec3d[int(r.get('record iteration', 0))].append(r)
    asm = {}
    if os.path.exists(os.path.join(B, 'REC_ASSEMBLE_BENCH.txt')):
        for r in recs(os.path.join(B, 'REC_ASSEMBLE_BENCH.txt')):
            try: asm[int(r.get('record iteration', 0))] = r
            except ValueError: pass
    rates, rpt, fills, devs, besides, accs, wrs, mr, ms, mb, raccs, asmt, fsum, prates, pwalls, dbusy = ([] for _ in range(16))
    routes = Counter(); budgets = Counter(); tiles = Counter()
    nthr = nparts = 0
    for it, w in dense_it.items():
        ps = parts.get(it, [])
        if not ps: continue
        n = sum(fnum(p, 'match3D fill particles') for p in ps)
        nthr = int(fnum(ps[0], 'match3D worker threads')); nparts = int(fnum(ps[0], 'match3D nparts'))
        rates.append(n / w if w > 0 else float('nan'))
        sw = fnum(strat_it[it], 'refine3D matcher/scheduler') if it in strat_it else 0.0
        pwalls.append(sw)
        prates.append(n / sw if sw > 0 else float('nan'))
        fills.append(max(fnum(p, 'match3D table fill') for p in ps))
        fsum.append(sum(fnum(p, 'match3D table fill') for p in ps))
        devs.append(sum(fnum(p, 'match3D fill tile submits (s)') + fnum(p, 'match3D fill tile collects (s)') +
                        fnum(p, 'match3D fill joint screen submits (s)') + fnum(p, 'match3D fill joint screen collects (s)') for p in ps))
        besides.append(sum(fnum(p, 'match3D fill device lane beside searches (') for p in ps))
        if any('match3D GPU device wait (s)' in p for p in ps) and fills[-1] > 0:
            dbusy.append(sum(fnum(p, 'match3D GPU device wait (s)') for p in ps) / fills[-1])
        for p in ps:
            routes[p.get('match3D compute route', '?')] += 1
            if 'match3D GPU budget' in p: budgets[p['match3D GPU budget']] += 1
        rs = rec3d.get(it, [])
        if rs:
            accs.append(max(fnum(r, 'rec3D accumulator set-up') for r in rs))
            wrs.append(max(fnum(r, 'rec3D partial write') for r in rs))
            raccs.append(max(fnum(r, 'rec3D accumulation') for r in rs))
        a = asm.get(it)
        if a:
            mr.append(fnum(a, 'rec_assemble raw read')); ms.append(fnum(a, 'rec_assemble raw summation'))
            mb.append(fnum(a, 'rec_assemble raw bytes read')); asmt.append(fnum(a, 'rec_assemble total time'))
    rss = max((fnum(p, 'match3D peak RSS (bytes)') for ps in parts.values() for p in ps), default=0) / 1e9
    gpk = max((fnum(p, 'match3D GPU peak memory (bytes)') for ps in parts.values() for p in ps), default=0) / 1e9
    node = 0.0
    for f in glob.glob(os.path.join(d, 'memory_usage_*.csv')) + glob.glob(os.path.join(d, '*_solve3D', 'memory_usage_*.csv')):
        for l in open(f):
            if ',finish,' in l and 'simple_exec:solve3D' in l:
                node = max(node, float(l.split(',')[14]) / 1e9)
    wall = ''
    if os.path.exists(os.path.join(d, 'time.txt')):
        m = re.search(r'([\d.]+) real', open(os.path.join(d, 'time.txt')).read()); wall = m.group(1) if m else ''
    busy = {}
    cb = os.path.join(d, 'corebusy.txt')
    if os.path.exists(cb):
        for l in open(cb):
            m = re.match(r'kind (\S+)\s+cores\s+\d+\s+busy\s+([\d.]+)', l)
            if m: busy[m.group(1)] = float(m.group(2))
    fsc = ''; stages = []; cur = None; it_now = 0
    lg = os.path.join(d, 'solve3D.log')
    if os.path.exists(lg):
        for l in open(lg, errors='replace'):
            if l.startswith('>>> FINAL FSC CHECK'):
                m = re.search(r'direct FSC=0.5/0.143 at shells \d+/\d+ \(([\d.]+)/([\d.]+) A\)', l)
                if m: fsc = m.group(2)
            m = re.match(r'>>> STAGE\s+(\d+) WITH', l)
            if m: cur = {'stage': int(m.group(1)), 'its': [], 'inserted': 0}; stages.append(cur)
            m = re.match(r'>>> ITERATION\s+(\d+)', l)
            if m and cur is not None: cur['its'].append(int(m.group(1)))
            if (l.startswith('>>> POSES INSERTED') or l.startswith('>>> INSERTION CONE')) and cur is not None: cur['inserted'] += 1
    row = dict(run=os.path.basename(d.rstrip('/')), ndns=len(dense_it), med_dns=med(list(dense_it.values())),
               sum_dns=sum(dense_it.values()), nall=len(all_w), sum_all=sum(all_w), wall=wall, rate=med(rates),
               nthr=nthr, nparts=nparts, fill_max=med(fills), dev_sum=med(devs), beside=med(besides), dbusy=med(dbusy), acc_set=med(accs),
               raw_wr=med(wrs), m_read=med(mr), m_sum=med(ms), m_bytes=med(mb) / 1e9, rss_part=rss, node_pk=node,
               gpu_pk=gpk, rec_acc=med(raccs), fill_sum=med(fsum), prate=med(prates), pwall=med(pwalls), asm=med(asmt), busy=busy, fsc=fsc, routes=dict(routes), budget=dict(budgets), stages=stages, mode_it=mode_it)
    return row

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    detail = '--detail' in sys.argv
    hdr = '%-26s %4s %7s %7s %4s %7s %7s %6s %6s %6s %6s %5s %6s %6s %5s %5s %5s %6s %5s %5s %5s %6s'
    print(hdr % ('run', 'ndns', 'med_dns', 'sum_dns', 'nall', 'sum_all', 'wall', 'rate', 'fillmx', 'dev', 'beside', 'dbusy',
                 'accset', 'rawwr', 'mread', 'msum', 'mGB', 'rssGB', 'nodeG', 'gpuG', 'fsc', 'np*thr'))
    for d in args:
        r = analyse(d, detail)
        if r is None: print('%-26s no BENCH' % os.path.basename(d.rstrip('/'))); continue
        print('%-26s %4d %7.2f %7.1f %4d %7.1f %7s %6.0f %6.2f %6.2f %6.2f %5.2f %6.2f %6.2f %5.2f %5.2f %5.2f %6.2f %5.1f %5.2f %5s %6s'
              % (r['run'], r['ndns'], r['med_dns'], r['sum_dns'], r['nall'], r['sum_all'], r['wall'], r['rate'],
                 r['fill_max'], r['dev_sum'], r['beside'], r['dbusy'], r['acc_set'], r['raw_wr'], r['m_read'], r['m_sum'],
                 r['m_bytes'], r['rss_part'], r['node_pk'], r['gpu_pk'], r['fsc'], '%dx%d' % (r['nparts'], r['nthr'])))
        if detail:
            print('   fill summed over parts (median dense) %.2f s; rec accumulation (slowest part, median dense) %.2f s; assembly total (median dense) %.2f s; busy core-s %s'
                  % (r['fill_sum'], r['rec_acc'], r['asm'], r['busy']))
            print('   routes (dense part records):', r['routes'])
            for b, c in r['budget'].items(): print('   GPU budget x%d: %s' % (c, b))
            for s in r['stages']:
                modes = Counter(r['mode_it'].get(i, '?') for i in s['its'])
                elig = 'raw only (topk>1 insertion extras)' if s['inserted'] else 'eligible for planes'
                print('   stage %d: %d iterations %s, insertion lines %d -> %s'
                      % (s['stage'], len(s['its']), dict(modes), s['inserted'], elig))

if __name__ == '__main__':
    main()
