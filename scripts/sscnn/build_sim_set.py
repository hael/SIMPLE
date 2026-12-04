#!/usr/bin/env python3
"""Simulated class averages made by SIMPLE itself, with exact helix and strand ground truth and junk negatives.

Per input map (an EMDB map prepared by emdb_prep.py, a variant from map_variants.py, or an atomic model) and per run:
  1. maps: ready-made from --maps-from DIR/_maps_<name>/ (full.mrc, helix.mrc, strand.mrc, model.json), or from an
     atomic model in --models (models_to_pdb.py, then pdb2mrc of the full model, its helix and its strand atoms)
  2. simulate_particles: --nptcls protein particles, random views, CTF (defocus 1.0-2.5 um), B-factor, picking error,
     at a particle SNR drawn log-uniform from [--snr-min, --snr-max] (or fixed by --snrs), keyed on the map's name.
     SIMPLE's noise is sqrt(image variance / snr), and a particle's image variance grows as the fourth power of its
     diameter (area x projected thickness squared), so at one SNR a 50 A particle would get 9x less noise per pixel than
     a 150 A one. The drawn SNR is the SNR of a particle --snr-ref-diam (150 A) wide, and SIMPLE gets
     snr x (diameter / --snr-ref-diam)^4: the noise per pixel is then the same at every size (measured with SIMPLE on
     50 and 150 A spheres of one density: noise sd 0.34 and 0.32), as the dose makes it in real data, and a small
     particle's thinner projection stands out less (--snr-ref-diam 0: SIMPLE gets the drawn SNR, as before 2026-11-19)
  3. junk.py: the CTF convention checked against SIMPLE's own particles (correlation >= 0.99), then --junk-frac x
     --nptcls junk particles appended (empty ice, edges, dense blobs, aggregates, ice gradients, equal shares), and an
     ice gradient under --protein-gradient-frac of the protein particles
  4. new_project, import_particles, solve2D with --ncls classes and a mask of the particle's diameter + 40 A
  5. for full, helix and strand in turn: noise-free particles in the protein particles' views (no CTF, same B-factor),
     averaged per class with solve2D's alignment by sim_truth.py (junk counts as zero), then deleted
  6. sim_truth.py summary: per class population, junk count, transfer, the truth as it survives in the class average,
     the band-passed targets and the helix and strand visibility numbers
Kept per run in --out/<name>_r<k>/: cavgs.mrc with its halves, the truth maps (MRC files, or with --compact all of them,
raw and derived, as 16-bit arrays in truth.npz), classes.tsv, cls2D.txt, conv.json, junk.json, oris.txt.gz,
ptcl2D.txt.gz, run.json. A run whose run.json exists is skipped. The disk peak is the noisy stack:
(1 + junk-frac) x nptcls x box^2 x 4 bytes.

Usage: python -I build_sim_set.py (--models DIR | --maps-from DIR) --out DIR [--runs 2] [--snrs 0.01,0.001] [options]
SIMPLE's environment (SIMPLE_PATH, SIMPLE_QSYS, SIMPLE_EMAIL) must be set.
"""
import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd, log, cwd):
    with open(os.path.join(cwd, log), 'w') as f:
        r = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    text = open(os.path.join(cwd, log), errors='replace').read()
    usage = 'Required input parameters' in text          # SIMPLE prints its usage and exits 0 when a required key is missing
    if r.returncode != 0 or usage:
        lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith(('#', 'at '))]
        tail = '\n'.join(lines[-12:])
        why = 'printed its usage (a required key missing: another SIMPLE version?)' if usage else f'failed (exit {r.returncode})'
        raise RuntimeError(f'{" ".join(cmd[:2])} {why}; its log {os.path.join(cwd, log)} ends:\n{tail}')


def py(args, cwd):
    r = subprocess.run([sys.executable, '-I'] + args, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'{os.path.basename(args[0])} failed: {r.stderr[-2000:]}')
    return r.stdout


def field(exe, projfile, oritype, out, cwd):
    with open(out, 'w') as f:
        subprocess.run([exe, 'prg=print_project_field', f'projfile={projfile}', f'oritype={oritype}'], cwd=cwd,
                       stdout=f, stderr=subprocess.DEVNULL, check=True)


def gzip_to(src, dst):
    with open(src, 'rb') as f, gzip.open(dst, 'wb') as g:
        shutil.copyfileobj(f, g)


def make_maps(exe, cif, mdir, c):
    os.makedirs(mdir, exist_ok=True)
    out = py([os.path.join(HERE, 'models_to_pdb.py'), '--cif', cif, '--box', str(c.box), '--smpd', str(c.smpd), '--out', mdir], mdir)
    diam = float(out.split('diameter ')[1].split(' A')[0])
    nstrand = int(out.split(' helix, ')[1].split(' strand')[0])
    for m in ('full', 'helix') + (('strand',) if nstrand > 0 else ()):
        run([exe, 'prg=pdb2mrc', f'pdbfile={m}.pdb', f'outvol={m}.mrc', f'smpd={c.smpd}', f'vol_dim={c.box}', 'center_pdb=no'],
            f'pdb2mrc_{m}.log', mdir)
    json.dump({'diam': diam, 'info': out.strip()}, open(os.path.join(mdir, 'model.json'), 'w'))


def compact(rdir):
    """Every truth map (raw and derived) as 16-bit arrays in truth.npz; the truth MRC files deleted."""
    sys.path.insert(0, HERE)
    import ss_trainer as T
    arrays = {}
    for k in ('full', 'helix', 'strand', 'full_on_cavg', 'helix_on_cavg', 'strand_on_cavg', 'helix_band', 'strand_band'):
        p = os.path.join(rdir, f'truth_{k}.mrc')
        if os.path.exists(p):
            arrays[k] = T.read_mrc(p)[0].astype(np.float16)
    np.savez_compressed(os.path.join(rdir, 'truth.npz'), **arrays)
    for f in os.listdir(rdir):
        if f.startswith('truth_') and f.endswith('.mrc'):
            os.remove(os.path.join(rdir, f))


def scaled_maps(mdir, work):
    """The run's input maps (full, helix, strand) in work/maps, scaled together so that the full map's largest value is
    1. EMDB maps keep their own density scale, and SIMPLE stops on an image variance below 1e-10 (TINY, 'variance of
    image is zero'), which a weak map's projections reach (GLIC, EMD-62941, map sd 0.00037). The scale cancels
    downstream: class averages are normalised, the transfer H absorbs it, junk follows the measured noise."""
    sys.path.insert(0, HERE)
    import ss_trainer as T
    from simulate_cavgs import write_mrc
    full = T.read_mrc(os.path.join(mdir, 'full.mrc'))[0]
    k = 1.0 / float(np.abs(full).max())
    out = os.path.join(work, 'maps')
    os.makedirs(out)
    for lab in ('full', 'helix', 'strand'):
        p = os.path.join(mdir, f'{lab}.mrc')
        if os.path.exists(p):
            v, smpd = T.read_mrc(p)[:2]
            write_mrc(os.path.join(out, f'{lab}.mrc'), (v * k).astype(np.float32), smpd)
    return out


def one_run(exe, name, mdir, rdir, snr, seed, c):
    t0 = time.time()
    mdir, rdir = os.path.abspath(mdir), os.path.abspath(rdir)   # SIMPLE runs inside the work folder
    diam = json.load(open(os.path.join(mdir, 'model.json')))['diam']
    msk = min(diam + 40.0, (c.box - 6) * c.smpd)
    snr_sim = snr * (diam / c.snr_ref_diam) ** 4 if c.snr_ref_diam > 0 else snr   # the same noise per pixel at any size
    work = rdir + '_work'
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    common = ['pgrp=c1', f'mskdiam={msk:.1f}', f'smpd={c.smpd}', f'nthr={c.nthr}']
    vdir = scaled_maps(mdir, work)                                    # the maps SIMPLE projects
    run([exe, 'prg=simulate_particles', f'vol1={vdir}/full.mrc', 'outstk=ptcls.mrcs', 'outfile=oris.txt', f'nptcls={c.nptcls}',
         f'snr={snr_sim:.6f}', 'kv=300', 'cs=2.7', 'fraca=0.1', 'defocus=1.75', 'dferr=0.75', 'astigerr=0.1', 'sherr=3',
         f'bfac={c.bfac}', 'ctf=yes'] + common, 'sim_noisy.log', work)
    shutil.copy(os.path.join(work, 'oris.txt'), os.path.join(work, 'oris_prot.txt'))
    # the CTF convention of the junk, against SIMPLE's own particles
    run([exe, 'prg=simulate_particles', f'vol1={vdir}/full.mrc', 'oritab=oris_prot.txt', 'outstk=chk_ctf.mrcs',
         'outfile=chk1.txt', 'nptcls=20', 'snr=10', 'ctf=yes'] + common, 'chk_ctf.log', work)
    run([exe, 'prg=simulate_particles', f'vol1={vdir}/full.mrc', 'oritab=oris_prot.txt', 'outstk=chk_raw.mrcs',
         'outfile=chk2.txt', 'nptcls=20', 'snr=10', 'ctf=no'] + common, 'chk_raw.log', work)
    conv = json.loads(py([os.path.join(HERE, 'junk.py'), 'check', '--ctf', 'chk_ctf.mrcs', '--noctf', 'chk_raw.mrcs',
                          '--oris', 'oris_prot.txt', '--smpd', str(c.smpd)], work).strip().splitlines()[-1])
    if conv['cc'] < 0.99:
        raise RuntimeError(f'the junk CTF does not reproduce SIMPLE\'s (cc {conv["cc"]:.3f})')
    json.dump(conv, open(os.path.join(work, 'ctfconv.json'), 'w'))
    njunk = int(round(c.junk_frac * c.nptcls))
    os.makedirs(rdir, exist_ok=True)
    py([os.path.join(HERE, 'junk.py'), 'add', '--stk', 'ptcls.mrcs', '--oris', 'oris.txt', '--n', str(njunk),
        '--kinds', os.path.join(rdir, 'junk.json'), '--smpd', str(c.smpd), '--snr', f'{snr_sim:.6f}', '--bfac', str(c.bfac),
        '--conv', 'ctfconv.json', '--seed', str(seed), '--protein-gradient-frac', str(c.protein_gradient_frac)], work)
    # the 2D analysis
    run([exe, 'prg=new_project', 'projname=proj'], 'new_project.log', work)
    pdir = os.path.join(work, 'proj')
    run([exe, 'prg=import_particles', 'projfile=proj.simple', f'stk={work}/ptcls.mrcs', f'deftab={work}/oris.txt',
         f'smpd={c.smpd}', 'kv=300', 'cs=2.7', 'fraca=0.1', 'ctf=yes'], 'import.log', pdir)
    run([exe, 'prg=solve2D', 'projfile=1_import_particles/proj.simple', f'ncls={c.ncls}', f'mskdiam={msk:.1f}',
         f'nthr={c.nthr}'], 'solve2D.log', pdir)
    sdir = os.path.join(pdir, '2_solve2D')
    cav = sorted(f for f in os.listdir(sdir) if f.startswith('cavgs_iter') and f.endswith('.mrc')
                 and '_even' not in f and '_odd' not in f and '_ranked' not in f)[-1]
    field(exe, os.path.join(sdir, 'proj.simple'), 'ptcl2D', os.path.join(work, 'ptcl2D.txt'), work)
    field(exe, os.path.join(sdir, 'proj.simple'), 'cls2D', os.path.join(rdir, 'cls2D.txt'), work)
    for src, dst in ((cav, 'cavgs.mrc'), (cav[:-4] + '_even.mrc', 'cavgs_even.mrc'), (cav[:-4] + '_odd.mrc', 'cavgs_odd.mrc')):
        shutil.copy(os.path.join(sdir, src), os.path.join(rdir, dst))
    os.remove(os.path.join(work, 'ptcls.mrcs'))
    # the ground truth, one noise-free stack at a time
    log = []
    base = ['--cavgs', os.path.join(rdir, 'cavgs.mrc'), '--ptcl2d', os.path.join(work, 'ptcl2D.txt'),
            '--nprot', str(c.nptcls), '--mskdiam', f'{msk:.1f}', '--out', rdir]
    for lab in ('full', 'helix', 'strand'):
        if not os.path.exists(os.path.join(vdir, f'{lab}.mrc')):
            continue
        run([exe, 'prg=simulate_particles', f'vol1={vdir}/{lab}.mrc', 'oritab=oris_prot.txt', f'outstk=clean_{lab}.mrcs',
             f'outfile=oris_clean_{lab}.txt', f'nptcls={c.nptcls}', 'snr=10', 'ctf=no', f'bfac={c.bfac}'] + common,
            f'sim_clean_{lab}.log', work)
        extra = [] if lab == 'full' else ['--conv', os.path.join(rdir, 'conv.json')]
        log += py([os.path.join(HERE, 'sim_truth.py'), 'average', '--label', lab, '--clean',
                   os.path.join(work, f'clean_{lab}.mrcs')] + base + extra, work).strip().splitlines()
        os.remove(os.path.join(work, f'clean_{lab}.mrcs'))
    log += py([os.path.join(HERE, 'sim_truth.py'), 'summary', '--cls2d', os.path.join(rdir, 'cls2D.txt')] + base,
              work).strip().splitlines()
    if c.compact:
        compact(rdir)
    gzip_to(os.path.join(work, 'oris.txt'), os.path.join(rdir, 'oris.txt.gz'))
    gzip_to(os.path.join(work, 'ptcl2D.txt'), os.path.join(rdir, 'ptcl2D.txt.gz'))
    shutil.rmtree(work)
    info = {'model': name, 'snr': snr, 'snr_sim': snr_sim, 'snr_ref_diam': c.snr_ref_diam, 'nptcls': c.nptcls, 'njunk': njunk, 'protein_gradient_frac': c.protein_gradient_frac,
            'ncls': c.ncls, 'box': c.box, 'smpd': c.smpd, 'bfac': c.bfac, 'mskdiam': msk, 'diam': diam,
            'ctf_check_cc': conv['cc'], 'compact': c.compact, 'seconds': round(time.time() - t0), 'log': log}
    json.dump(info, open(os.path.join(rdir, 'run.json'), 'w'), indent=1)
    return info


def add_sim_options(ap):
    """The simulation's options, shared with build_emdb_set.py."""
    ap.add_argument('--box', type=int, default=160, help='box (pixels) of maps, particles and class averages {160}')
    ap.add_argument('--smpd', type=float, default=2.0, help='pixel size (A) {2.0}')
    ap.add_argument('--nptcls', type=int, default=5000, help='protein particles per run {5000}')
    ap.add_argument('--ncls', type=int, default=60, help='solve2D classes {60}')
    ap.add_argument('--junk-frac', type=float, default=1.0, help='junk particles per protein particle {1.0: half of all}')
    ap.add_argument('--protein-gradient-frac', type=float, default=0.3, help='share of protein particles on an ice gradient {0.3}')
    ap.add_argument('--bfac', type=float, default=150.0, help='B-factor (A^2) {150}')
    ap.add_argument('--snr-min', type=float, default=0.001, help='particle SNR range, log-uniform {0.001}')
    ap.add_argument('--snr-max', type=float, default=0.03, help='{0.03}')
    ap.add_argument('--snr-ref-diam', type=float, default=150.0,
                    help='the drawn SNR is that of a particle this wide (A); 0: SIMPLE gets the drawn SNR {150}')
    ap.add_argument('--nthr', type=int, default=16, help='threads of each SIMPLE program {16}')
    ap.add_argument('--compact', action='store_true', help='all truth maps as 16-bit arrays in truth.npz instead of MRC files')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--models')
    ap.add_argument('--maps-from')
    ap.add_argument('--out', required=True)
    ap.add_argument('--runs', type=int, default=2)
    ap.add_argument('--snrs', default='')
    ap.add_argument('--seed', type=int, default=1)
    add_sim_options(ap)
    a = ap.parse_args()
    for k in ('models', 'maps_from', 'out'):
        if getattr(a, k):
            setattr(a, k, os.path.abspath(getattr(a, k)))
    exe = os.path.join(os.path.abspath(os.environ['SIMPLE_PATH']), 'bin', 'simple_exec')
    os.makedirs(a.out, exist_ok=True)
    if a.maps_from:
        items = [(d[len('_maps_'):], os.path.join(a.maps_from, d), None)
                 for d in sorted(os.listdir(a.maps_from)) if d.startswith('_maps_')]
    elif a.models:
        items = [(f.split('-')[0], os.path.join(a.out, '_maps_' + f.split('-')[0]), os.path.join(a.models, f))
                 for f in sorted(os.listdir(a.models)) if f.endswith('.cif.gz')]
    else:
        raise SystemExit('give --models or --maps-from')
    fixed = [float(x) for x in a.snrs.split(',') if x]
    if fixed and len(fixed) != a.runs:
        raise SystemExit('--snrs needs one value per run')
    for name, mdir, cif in items:
        key = zlib.crc32(name.encode())                     # draws keyed on the name, not on the position in the list
        rng = np.random.default_rng([a.seed, key])
        for k in range(a.runs):
            snr = fixed[k] if fixed else float(np.exp(rng.uniform(np.log(a.snr_min), np.log(a.snr_max))))
            rdir = os.path.join(a.out, f'{name}_r{k + 1}')
            if os.path.exists(os.path.join(rdir, 'run.json')):
                print(f'{name} run {k + 1}: done before, skipped')
                continue
            if cif and not os.path.exists(os.path.join(mdir, 'model.json')):
                make_maps(exe, cif, mdir, a)
            info = one_run(exe, name, mdir, rdir, snr, (a.seed * 7919 + key * 10 + k) % (2 ** 31), a)
            print(f'{name} run {k + 1}: snr {snr:.4f}, {info["seconds"]} s; ' + ' | '.join(l for l in info['log'] if 'classes with' in l))
            sys.stdout.flush()
        if cif and all(os.path.exists(os.path.join(a.out, f'{name}_r{k + 1}', 'run.json')) for k in range(a.runs)):
            shutil.rmtree(mdir, ignore_errors=True)


if __name__ == '__main__':
    main()
