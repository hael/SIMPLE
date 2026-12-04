#!/usr/bin/env python3
"""The EMDB training set, entry by entry, several entries at a time: download, prepare, simulate, keep, clean up.

Per entry of --entries (a TSV: emdb_id, pdb_id, group, label; lines starting with # are skipped):
  0. the entry's reported resolution read from EMDB; the entry is skipped (and recorded) unless it is better than
     --max-res (4.5 A)
  1. both half maps (EMDB) and the deposited model (RCSB, in the map's frame) downloaded into a new empty folder
  2. emdb_prep.py; the entry is skipped (and recorded) if the map-model correlation is below --min-cc or the particle is
     wider than --max-diam
  3. map_variants.py: low-passed and phase-randomised variants. --coverage full (the default since 2026-11-19): one of
     each at every cutoff of --cutoffs; --coverage rotate: one of each, their cutoffs cycling between entries (entry k:
     low-passed at cutoffs[k], phase-randomised at cutoffs[k + 1], modulo their number)
     and the composition variant (--kinds sub): the map without its smallest chains, another object of the same
     complex; an entry whose model gives none (one chain) has no composition runs (composition/<id>/sub.json)
  4. build_sim_set.py: --runs runs of the map at random particle SNRs, one run of each low-passed and
     phase-randomised variant, --sub-runs runs of the composition variant (0: none)
  5. the downloads and the maps deleted (model.json kept). If a later round needs runs that are missing (full
     coverage after rotate, more --runs, composition runs on a set built without them), the maps are downloaded and
     prepared again
Folders in --set: maps/<id>/, variants/<id>/, composition/<id>/, runs/<id>_r<k>/, runs/<id>_<lp|pr><cutoff>_r1/ and
runs/<id>_sub_r<k>/, logs/<id>.log, status/<id>.json, and entries.tsv (one line per finished entry). An entry whose
runs all exist is skipped, so this can be restarted. Before the first entry, a small run on a made-up map checks that SIMPLE works here (--no-preflight skips
it). With --jobs N, N entries run at once, each in its own folders; an entry starts only with at least
--min-free-gb of free disk.

Usage: python -I build_emdb_set.py --entries entries.tsv --set SET_DIR [--jobs 1] [--nthr 16] [--runs 2]
       [--cutoffs 15,30,50] [--sub-runs 2] [simulation options of build_sim_set.py]
SIMPLE's environment (SIMPLE_PATH, SIMPLE_QSYS, SIMPLE_EMAIL) must be set. Downloads are read as data only.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from build_sim_set import add_sim_options, one_run   # noqa: E402

SIM_KEYS = ('box', 'smpd', 'nptcls', 'ncls', 'junk_frac', 'protein_gradient_frac', 'bfac', 'snr_min', 'snr_max', 'snr_ref_diam',
            'nthr')


def fetch(url, path, tries=3):
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=900) as r, open(path, 'wb') as f:
                shutil.copyfileobj(r, f, 1 << 20)
            return
        except Exception:
            if t == tries - 1:
                raise
            time.sleep(10)


def reported_resolution(eid):
    """The resolution (A) EMDB reports for an entry."""
    for t in range(3):
        try:
            with urllib.request.urlopen(f'https://www.ebi.ac.uk/emdb/api/entry/{eid}', timeout=120) as r:
                e = json.load(r)
            fr = e['structure_determination_list']['structure_determination'][0]['image_processing'][0]['final_reconstruction']
            return float(fr['resolution']['valueOf_'])
        except Exception:
            if t == 2:
                raise
            time.sleep(10)


def py(args):
    r = subprocess.run([sys.executable, '-I'] + args, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'{os.path.basename(args[0])} failed: {r.stderr[-1500:]}')
    return r.stdout


def free_gb(path):
    st = os.statvfs(path)
    return st.f_bavail * st.f_frsize / 1e9


def sim_args(a):
    out = []
    for k in SIM_KEYS:
        out += ['--' + k.replace('_', '-'), str(getattr(a, k))]
    return out + (['--compact'] if a.compact else [])


def read_entries(path):
    return [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]


def preflight(a):
    """One small run on a made-up map, end to end, before anything is downloaded: it stops the build at once, with
    SIMPLE's own message, when SIMPLE on this machine does not run (another version, a missing library, a wrong
    environment). Its folder is kept on failure."""
    import types
    import numpy as np
    from simulate_cavgs import write_mrc
    d = os.path.join(a.set, 'preflight')
    shutil.rmtree(d, ignore_errors=True)
    mdir = os.path.join(d, '_maps_preflight')
    os.makedirs(mdir)
    n, smpd = 64, a.smpd
    g = (np.arange(n) - n // 2) * smpd
    z, y, x = np.meshgrid(g, g, g, indexing='ij')
    helix = np.zeros((n, n, n))
    for (cx, cy), axis in (((-12, 0), x), ((10, -10), y), ((8, 14), z)):   # three 5 A rods, 40 A long
        other = [v for v in (x, y, z) if v is not axis]
        r2 = (other[0] - cx) ** 2 + (other[1] - cy) ** 2
        helix += np.exp(-r2 / (2 * 5.0 ** 2)) * (np.abs(axis) < 20)
    strand = np.exp(-((z + 14) ** 2) / (2 * 2.0 ** 2)) * (np.abs(x) < 12) * (np.abs(y) < 12)   # a slab
    blob = np.exp(-((x - 4) ** 2 + (y - 4) ** 2 + z ** 2) / (2 * 12.0 ** 2))
    for name, vol in (('full', helix + strand + 0.5 * blob), ('helix', helix), ('strand', strand)):
        write_mrc(os.path.join(mdir, f'{name}.mrc'), vol.astype(np.float32), smpd)
    json.dump({'diam': 70.0, 'info': 'preflight'}, open(os.path.join(mdir, 'model.json'), 'w'))
    c = types.SimpleNamespace(box=n, smpd=smpd, nptcls=300, ncls=4, junk_frac=0.2, protein_gradient_frac=a.protein_gradient_frac,
                              bfac=a.bfac, nthr=min(a.nthr, 8), compact=a.compact, snr_ref_diam=a.snr_ref_diam)
    exe = os.path.join(os.path.abspath(os.environ['SIMPLE_PATH']), 'bin', 'simple_exec')
    t0 = time.time()
    try:
        one_run(exe, 'preflight', mdir, os.path.join(d, 'run'), 0.05, 1, c)
    except Exception as ex:
        print(f'preflight FAILED: a small run on a made-up map did not get through, so nothing was started.\n{ex}\n'
              f'Its files are in {d}.')
        sys.exit(1)
    shutil.rmtree(d)
    print(f'preflight: a small run on a made-up map went through in {time.time() - t0:.0f} s')
    sys.stdout.flush()


def sub_names(a, eid):
    """The names of the entry's composition runs: none with --sub-runs 0 or when its model gave no variant."""
    rec = os.path.join(a.set, 'composition', eid, 'sub.json')
    if os.path.exists(rec) and not json.load(open(rec))['made']:
        return []
    return [f'{eid}_sub_r{r + 1}' for r in range(a.sub_runs)]


def run_names(a, k, eid):
    """The entry's variants as (kind, cutoff) and the names of all its runs."""
    cuts = [int(x) for x in a.cutoffs.split(',')]
    if a.coverage == 'full':
        variants = [('lp', c) for c in cuts] + [('pr', c) for c in cuts]
    else:
        variants = [('lp', cuts[k % len(cuts)]), ('pr', cuts[(k + 1) % len(cuts)])]
    names = [f'{eid}_r{r + 1}' for r in range(a.runs)] + [f'{eid}_{kind}{c}_r1' for kind, c in variants] + sub_names(a, eid)
    return variants, names


def prepare(a, eid, pdb, mdir):
    """Both half maps and the model downloaded into a new empty folder, emdb_prep.py into mdir, the downloads deleted."""
    num = eid.split('-')[1]
    dl = os.path.join(a.set, 'downloads', eid)
    shutil.rmtree(dl, ignore_errors=True)
    os.makedirs(dl)
    base = f'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/{eid}/other/emd_{num}_half_map_'
    for h in (1, 2):
        fetch(f'{base}{h}.map.gz', os.path.join(dl, f'half{h}.map.gz'))
    fetch(f'https://files.rcsb.org/download/{pdb.upper()}.cif.gz', os.path.join(dl, 'model.cif.gz'))
    py([os.path.join(HERE, 'emdb_prep.py'), '--model', os.path.join(dl, 'model.cif.gz'), '--half1',
        os.path.join(dl, 'half1.map.gz'), '--half2', os.path.join(dl, 'half2.map.gz'), '--out', mdir,
        '--box', str(a.box), '--smpd', str(a.smpd)])
    shutil.rmtree(dl)


def do_entry(a, k, eid, pdb, group, label):
    """One entry, start to end; returns its status record."""
    S = a.set
    t0 = time.time()
    variants, names = run_names(a, k, eid)
    mroot = os.path.join(S, 'maps', eid)
    vroot = os.path.join(S, 'variants', eid)
    sroot = os.path.join(S, 'composition', eid)
    mdir = os.path.join(mroot, f'_maps_{eid}')
    rec = {'emdb': eid, 'pdb': pdb, 'group': group, 'label': label}
    res = reported_resolution(eid)
    rec['res_A'] = res
    if res >= a.max_res:
        rec['status'] = f'skipped: reported resolution {res:.2f} A, not better than {a.max_res} A'
        return rec
    if not os.path.exists(os.path.join(mdir, 'model.json')):
        prepare(a, eid, pdb, mdir)
    m = json.load(open(os.path.join(mdir, 'model.json')))
    rec.update({'diam_A': round(m['diam'], 1), 'model_cc': round(m['cc_model'], 3), 'outside_frac': round(m['outside_frac'], 3),
                'info': m['info']})
    max_diam = a.max_diam if a.max_diam else 0.82 * a.box * a.smpd
    if m['cc_model'] < a.min_cc or m['diam'] > max_diam:
        rec['status'] = f'skipped: map-model cc {m["cc_model"]:.2f}, diameter {m["diam"]:.0f} A (max {max_diam:.0f})'
        shutil.rmtree(mroot, ignore_errors=True)
        return rec
    missing = [n for n in names if not os.path.exists(os.path.join(S, 'runs', n, 'run.json'))]
    new_variants = [(kind, cut) for kind, cut in variants
                    if not os.path.exists(os.path.join(vroot, f'_maps_{eid}_{kind}{cut}', 'model.json'))]
    map_runs_missing = any(n.startswith(f'{eid}_r') for n in missing)
    new_sub = any(n.startswith(f'{eid}_sub_r') for n in missing) and \
        not os.path.exists(os.path.join(sroot, f'_maps_{eid}_sub', 'full.mrc'))
    have = lambda f: os.path.exists(os.path.join(mdir, f))   # noqa: E731
    if ((new_variants or map_runs_missing or new_sub) and not have('full.mrc')) or (new_sub and not have('atoms.npz')):
        print(f'{eid}: the prepared maps were deleted after an earlier round; preparing them again')
        sys.stdout.flush()
        prepare(a, eid, pdb, mdir)                     # deleted after an earlier, smaller round
    for kind, cut in new_variants:
        py([os.path.join(HERE, 'map_variants.py'), '--maps', mdir, '--out', vroot, '--cutoff', str(cut), '--kinds', kind])
    if new_sub:
        print(py([os.path.join(HERE, 'map_variants.py'), '--maps', mdir, '--out', sroot, '--kinds', 'sub']).strip())
        names = run_names(a, k, eid)[1]                # without the composition runs when the model gave no variant
    for src, nruns in ((mroot, a.runs), (vroot, 1)) + (((sroot, a.sub_runs),) if os.path.isdir(sroot) and a.sub_runs else ()):
        r = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'build_sim_set.py'), '--maps-from', src,
                            '--out', os.path.join(S, 'runs'), '--runs', str(nruns)] + sim_args(a), capture_output=True, text=True)
        print(r.stdout.strip())
        if r.returncode != 0:
            raise RuntimeError(f'build_sim_set failed:\n{r.stderr[-4000:]}')
    for d in [mdir] + [os.path.join(r, x) for r in (vroot, sroot) if os.path.isdir(r) for x in os.listdir(r)]:
        for f in ('full.mrc', 'helix.mrc', 'strand.mrc', 'atoms.npz'):
            p = os.path.join(d, f)
            if os.path.exists(p):
                os.remove(p)
    rec['status'] = f'done in {time.time() - t0:.0f} s'
    rec['runs'] = names
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--entries', required=True)
    ap.add_argument('--set', required=True)
    ap.add_argument('--jobs', type=int, default=1, help='entries at once {1}')
    ap.add_argument('--runs', type=int, default=2, help='runs of each map at random SNRs {2}')
    ap.add_argument('--cutoffs', default='15,30,50', help='variant cutoffs (A) {15,30,50}')
    ap.add_argument('--coverage', choices=('full', 'rotate'), default='full',
                    help='full: low-passed and phase-randomised variants at every cutoff; rotate: one of each, cutoffs '
                         'cycling between entries (the set before 2026-11-19) {full}')
    ap.add_argument('--sub-runs', type=int, default=2,
                    help='runs of the composition variant (the map without its smallest chains); 0: none {2}')
    ap.add_argument('--max-res', type=float, default=4.5, help='reported resolution must be better than this (A) {4.5}')
    ap.add_argument('--min-cc', type=float, default=0.3, help='least map-model correlation at 8 A {0.3}')
    ap.add_argument('--max-diam', type=float, default=0.0, help='widest particle (A) {0: 0.82 x box x smpd}')
    ap.add_argument('--min-free-gb', type=float, default=3.0, help='free disk needed to start an entry {3}')
    ap.add_argument('--no-preflight', action='store_true', help='skip the small check run before the build')
    ap.add_argument('--only', default='', help=argparse.SUPPRESS)
    add_sim_options(ap)
    a = ap.parse_args()
    a.set, a.entries = os.path.abspath(a.set), os.path.abspath(a.entries)
    S = a.set
    for d in ('downloads', 'maps', 'variants', 'composition', 'runs', 'logs', 'status'):
        os.makedirs(os.path.join(S, d), exist_ok=True)
    entries = read_entries(a.entries)
    if a.only:                                       # a child: one entry
        k = [e[0] for e in entries].index(a.only)
        eid, pdb, group, label = entries[k]
        try:
            rec = do_entry(a, k, eid, pdb, group, label)
        except Exception as ex:
            print(f'FAILED:\n{ex}')                     # the whole error, into logs/<id>.log
            msg = ' | '.join(l.strip() for l in str(ex).splitlines() if l.strip())
            rec = {'emdb': eid, 'pdb': pdb, 'group': group, 'label': label, 'status': f'failed: ...{msg[-600:]}'}
            shutil.rmtree(os.path.join(S, 'downloads', eid), ignore_errors=True)
        json.dump(rec, open(os.path.join(S, 'status', f'{eid}.json'), 'w'), indent=1)
        print(rec['status'])
        return
    todo = []
    for k, (eid, pdb, group, label) in enumerate(entries):
        names = run_names(a, k, eid)[1]
        if all(os.path.exists(os.path.join(S, 'runs', n, 'run.json')) for n in names):
            print(f'{eid}: done before, skipped')
        else:
            todo.append(eid)
    if todo and not a.no_preflight:
        preflight(a)
    log = os.path.join(S, 'entries.tsv')
    if not os.path.exists(log):
        open(log, 'w').write('emdb\tpdb\tgroup\tlabel\tstatus\tdiam_A\tmodel_cc\toutside_frac\tinfo\tres_A\n')
    running = {}
    me = [sys.executable, '-I', os.path.abspath(__file__), '--entries', a.entries, '--set', S, '--runs', str(a.runs),
          '--cutoffs', a.cutoffs, '--coverage', a.coverage, '--sub-runs', str(a.sub_runs), '--max-res', str(a.max_res), '--min-cc', str(a.min_cc), '--max-diam', str(a.max_diam)] + sim_args(a)
    print(f'{len(todo)} entries to do, {a.jobs} at a time, {a.nthr} threads each')
    sys.stdout.flush()
    while todo or running:
        for eid, (p, fh) in list(running.items()):
            if p.poll() is not None:
                fh.close()
                del running[eid]
                st = os.path.join(S, 'status', f'{eid}.json')
                rec = json.load(open(st)) if os.path.exists(st) else {'emdb': eid, 'status': f'exited {p.returncode}'}
                open(log, 'a').write('\t'.join(str(rec.get(k, '')) for k in ('emdb', 'pdb', 'group', 'label', 'status', 'diam_A',
                                                                            'model_cc', 'outside_frac', 'info', 'res_A')) + '\n')
                print(f'{time.strftime("%H:%M")} {eid}: {rec["status"]}; {free_gb(S):.1f} GB free')
                sys.stdout.flush()
        if todo and len(running) < a.jobs:
            if free_gb(S) >= a.min_free_gb:
                eid = todo.pop(0)
                fh = open(os.path.join(S, 'logs', f'{eid}.log'), 'w')
                running[eid] = (subprocess.Popen(me + ['--only', eid], stdout=fh, stderr=subprocess.STDOUT), fh)
                print(f'{time.strftime("%H:%M")} {eid}: started')
                sys.stdout.flush()
                continue
            if not running:
                print(f'stopping: {free_gb(S):.1f} GB free, {a.min_free_gb} needed to start an entry; {len(todo)} left')
                break
        time.sleep(10)


if __name__ == '__main__':
    main()
