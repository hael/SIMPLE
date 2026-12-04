#!/usr/bin/env python3
"""Variants of a prepared map: structure without visible secondary structure, and the same complex with a part missing.

  lp<L>  the full, helix and strand maps low-passed at L A: the particle's shape, no helices or sheets
  pr<L>  the full map's phases randomised beyond L A, confined to the particle's soft envelope, and rescaled shell by
         shell to the map's own power beyond L: high-resolution texture with the map's power spectrum and no secondary-structure geometry; the helix
         and strand truth low-passed at L (nothing real survives beyond it)
  sub    the composition variant, another object than the map: the full, helix and strand maps without the density of
         the model's smallest chains, the smallest first (ties in the model's order) until they hold at least
         --sub-min-frac of the model's electrons. Each voxel keeps the share of its density that the kept atoms have
         of all atoms near it (atoms blurred by SUB_SIGMA), so density far from the model (micelle, nanodisc) stays;
         the maps are then moved by whole voxels to put the kept atoms' centre at the box centre, and the diameter is
         measured again (the map's extent at the full map's density level). No variant for a model of one chain, or when the removal would take more than
         --sub-max-frac. Needs atoms.npz (emdb_prep.py); the outcome is recorded in OUT/sub.json either way.
The random phases come from the Fourier transform of a real noise volume, so the map stays real (Friedel symmetric).
Reads DIR/_maps_<name>/ (full.mrc, helix.mrc, strand.mrc, model.json) and writes DIR/_maps_<name>_lp<L>/,
DIR/_maps_<name>_pr<L>/ and DIR/_maps_<name>_sub/ in the same layout, for build_sim_set.py --maps-from.

Usage: python -I map_variants.py --maps DIR/_maps_<name> --out DIR --cutoff 15 [--seed 1] [--kinds lp,pr]
       python -I map_variants.py --maps DIR/_maps_<name> --out DIR --kinds sub [--sub-min-frac 0.15] [--sub-max-frac 0.6]
"""
import argparse
import json
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate_cavgs as sc   # noqa: E402
from emdb_prep import map_extent, splat_blur   # noqa: E402

SUB_SIGMA = 3.0        # A: the blur of the atoms that shares a voxel's density between the chains removed and kept


def read_vol(path):
    with open(path, 'rb') as f:
        h = f.read(1024)
        n = int(np.frombuffer(h[:4], '<i4')[0])
        smpd = float(np.frombuffer(h[40:44], '<f4')[0]) / n
        return np.fromfile(f, '<f4', n ** 3).reshape(n, n, n).astype(np.float64), smpd


def freq(n, smpd):
    f = np.fft.fftfreq(n, smpd)
    fr = np.fft.rfftfreq(n, smpd)
    return np.sqrt(f[:, None, None] ** 2 + f[None, :, None] ** 2 + fr[None, None, :] ** 2)


def lowpass(v, smpd, res, edge=0.3):
    """Low-pass with a one-sided cosine edge: all of what is coarser than res * (1 + edge), nothing finer than res."""
    f = freq(v.shape[0], smpd)
    lo, hi = 1.0 / (res * (1 + edge)), 1.0 / res
    w = np.where(f <= lo, 1.0, np.where(f >= hi, 0.0, 0.5 + 0.5 * np.cos(np.pi * (f - lo) / (hi - lo))))
    return np.fft.irfftn(np.fft.rfftn(v) * w, s=v.shape, axes=(0, 1, 2)), w


def removed_chains(mass, min_frac, max_frac):
    """The chains a composition variant loses and their share of the electrons: the smallest first (ties in the given
    order) until they hold at least min_frac; no chain when there is one chain only, or when that takes more than
    max_frac."""
    f = np.asarray(mass, float) / np.sum(mass)
    if len(f) < 2:
        return [], 0.0
    order = np.argsort(f, kind='stable')
    cum = np.cumsum(f[order])
    k = int(np.argmax(cum >= min_frac - 1e-9)) + 1
    if k == len(f) or cum[k - 1] > max_frac:
        return [], float(cum[k - 1])
    return order[:k].tolist(), float(cum[k - 1])


def composition(maps, out, name, full, vols, smpd, model, min_frac, max_frac):
    """The sub variant of the maps in OUT/_maps_<name>_sub, and OUT/sub.json: whether it was made, and of what."""
    os.makedirs(out, exist_ok=True)
    at = np.load(os.path.join(maps, 'atoms.npz'))
    pts, chain, w, labels = at['pts'].astype(np.float64), at['chain'], at['w'].astype(np.float64), at['labels']
    rem, frac = removed_chains(np.bincount(chain, w), min_frac, max_frac)
    if not rem:
        why = 'the model has one chain' if len(labels) < 2 else \
            f'removing at least {100 * min_frac:.0f}% of the model takes {100 * frac:.0f}%, more than {100 * max_frac:.0f}%'
        json.dump({'made': False, 'why': why}, open(os.path.join(out, 'sub.json'), 'w'), indent=1)
        print(f'{name}: no composition variant: {why}')
        return
    gone = np.isin(chain, rem)
    box, c0 = full.shape[0], full.shape[0] // 2
    blur = lambda p: np.clip(splat_blur(p, np.ones(len(p)), box, smpd, SUB_SIGMA), 0, None)   # noqa: E731
    d_rem, d_keep = blur(pts[gone]), blur(pts[~gone])
    eps = blur(np.array([[c0 * smpd] * 3]))[c0, c0, c0 + int(round(2 * SUB_SIGMA / smpd))]   # one atom, 2 sigma away
    keep = 1 - d_rem / (d_rem + d_keep + eps)
    com = np.average(pts[~gone], axis=0, weights=w[~gone])                 # x, y, z (A, box frame)
    sh = -np.rint(com / smpd - c0).astype(int)                            # voxels that centre the kept atoms
    move = lambda v: np.roll(v * keep, (int(sh[2]), int(sh[1]), int(sh[0])), (0, 1, 2))   # noqa: E731
    sub = move(full)
    left = pts[~gone] + sh * smpd
    model_diam = float(2 * np.percentile(np.linalg.norm(left - c0 * smpd, axis=1), 99.5))
    extent = map_extent(sub, smpd, model_diam, full)        # at the map's density level, not the variant's own
    d = os.path.join(out, f'_maps_{name}_sub')
    os.makedirs(d, exist_ok=True)
    sc.write_mrc(os.path.join(d, 'full.mrc'), sub.astype(np.float32), smpd)
    for k, v in vols.items():
        sc.write_mrc(os.path.join(d, f'{k}.mrc'), move(v).astype(np.float32), smpd)
    names = [str(labels[k]) for k in rem]
    dens = float(1 - np.clip(sub, 0, None).sum() / np.clip(full, 0, None).sum())
    rec = {'made': True, 'removed_chains': names, 'removed_frac': round(frac, 4), 'removed_density_frac': round(dens, 4),
           'shift_A': [float(x) * smpd for x in sh], 'diam': max(model_diam, extent), 'parent_diam': model['diam']}
    json.dump(dict(model, diam=max(model_diam, extent), model_diam=model_diam, map_extent=extent,
                   variant=f'without chains {", ".join(names)}: {100 * frac:.0f}% of the model', sub=rec),
              open(os.path.join(d, 'model.json'), 'w'), indent=1)
    json.dump(rec, open(os.path.join(out, 'sub.json'), 'w'), indent=1)
    print(f'{name}: wrote sub: without {len(names)} of {len(labels)} chains ({", ".join(names)}), {100 * frac:.0f}% of the '
          f'model and {100 * dens:.0f}% of the density; diameter {max(model_diam, extent):.0f} A (the map: {model["diam"]:.0f} A)')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--maps', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--cutoff', type=float, default=15.0)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--kinds', default='lp,pr', help='which variants, comma-separated: lp, pr, sub {lp,pr}')
    ap.add_argument('--sub-min-frac', type=float, default=0.15, help='sub: least share of the model removed {0.15}')
    ap.add_argument('--sub-max-frac', type=float, default=0.6, help='sub: largest share of the model removed {0.6}')
    a = ap.parse_args()
    name = os.path.basename(os.path.normpath(a.maps))[len('_maps_'):]
    full, smpd = read_vol(os.path.join(a.maps, 'full.mrc'))
    vols = {k: read_vol(os.path.join(a.maps, f'{k}.mrc'))[0] for k in ('helix', 'strand') if os.path.exists(os.path.join(a.maps, f'{k}.mrc'))}
    model = json.load(open(os.path.join(a.maps, 'model.json')))
    L = a.cutoff
    tag = f'{L:g}'
    kinds = a.kinds.split(',')
    if 'sub' in kinds:
        composition(a.maps, a.out, name, full, vols, smpd, model, a.sub_min_frac, a.sub_max_frac)
        kinds.remove('sub')
        if not kinds:
            return
    # lp: everything low-passed
    d = os.path.join(a.out, f'_maps_{name}_lp{tag}')
    if 'lp' not in kinds:
        d = None
    if d:
        os.makedirs(d, exist_ok=True)
        sc.write_mrc(os.path.join(d, 'full.mrc'), lowpass(full, smpd, L)[0].astype(np.float32), smpd)
        for k, v in vols.items():
            sc.write_mrc(os.path.join(d, f'{k}.mrc'), lowpass(v, smpd, L)[0].astype(np.float32), smpd)
        json.dump(dict(model, variant=f'low-passed at {L:g} A'), open(os.path.join(d, 'model.json'), 'w'), indent=1)
    if 'pr' not in kinds:
        print(f'{name}: wrote {",".join(kinds)}{tag}')
        return
    # pr: phases randomised beyond L, amplitudes kept, confined to the soft envelope
    rng = np.random.default_rng(a.seed)
    F = np.fft.rfftn(full)
    lo, w = lowpass(full, smpd, L)
    ph = np.fft.rfftn(rng.normal(size=full.shape))
    ph /= np.maximum(np.abs(ph), 1e-30)
    hi = np.fft.irfftn(np.abs(F) * ph * (1 - w), s=full.shape, axes=(0, 1, 2))
    env, _ = lowpass(full, smpd, 20.0)
    env = np.clip(env / (0.1 * env.max()), 0, 1)
    env, _ = lowpass(env, smpd, 15.0)
    env = np.clip(env, 0, 1)
    # the envelope removes most of the texture's power (it filled the box): restore the map's power shell by shell
    G = np.fft.rfftn(hi * env)
    f = freq(full.shape[0], smpd)
    sh = np.rint(f * full.shape[0] * smpd).astype(int)
    nsh = sh.max() + 1
    p_orig = np.bincount(sh.ravel(), (np.abs(F) ** 2 * (1 - w) ** 2).ravel(), nsh)
    p_now = np.bincount(sh.ravel(), (np.abs(G) ** 2).ravel(), nsh)
    gain = np.sqrt(np.where(p_now > 0, p_orig / np.where(p_now > 0, p_now, 1), 0.0))
    G *= gain[sh] * (1 - w)
    pr = lo + np.fft.irfftn(G, s=full.shape, axes=(0, 1, 2))
    d = os.path.join(a.out, f'_maps_{name}_pr{tag}')
    os.makedirs(d, exist_ok=True)
    sc.write_mrc(os.path.join(d, 'full.mrc'), pr.astype(np.float32), smpd)
    for k, v in vols.items():
        sc.write_mrc(os.path.join(d, f'{k}.mrc'), lowpass(v, smpd, L)[0].astype(np.float32), smpd)
    json.dump(dict(model, variant=f'phases randomised beyond {L:g} A'), open(os.path.join(d, 'model.json'), 'w'), indent=1)
    pf = (np.abs(np.fft.rfftn(pr)) ** 2)[w < 1].sum() / (np.abs(F) ** 2)[w < 1].sum()
    print(f'{name}: wrote lp{tag} and pr{tag}; power beyond {L:g} A kept by pr{tag} (after the envelope): {100 * pf:.0f}%')


if __name__ == '__main__':
    main()
