#!/usr/bin/env python3
"""Junk particles for the simulated sets, in equal shares: empty ice, edges (cracks, carbon), dense round blobs
(ethane), amorphous aggregates (irregular clusters of dense lumps with fine texture) and ice gradients (smooth thickness
ramps or steps). All but empty ice and gradients take SIMPLE's CTF; noise is matched to the protein particles. They are
appended to a particle stack and its orientation file; their ground truth is zero for every secondary structure. A
share of the protein particles can also be given an ice gradient (--protein-gradient-frac), as particles on uneven ice.

  check  the CTF convention: SIMPLE's noise-free CTF particles against this module's CTF applied to SIMPLE's
         noise-free CTF-free particles of the same views; prints the best convention and its correlation
  add    appends NJUNK junk particles to --stk and --oris, writes their kinds to --kinds (json)

SIMPLE's CTF (src/main/ctf/simple_ctf.f90): sin(pi lambda f^2 (df - 0.5 lambda^2 f^2 Cs) + atan(w / sqrt(1 - w^2))),
df(a) = 0.5 (dfx + dfy + cos(2 (a - angast)) (dfx - dfy)); applied, like simulate_particles, on a 2x padded image.

Usage: python -I junk.py check --ctf S --noctf S --oris O --smpd A
       python -I junk.py add --stk S --oris O --n N --kinds K.json --smpd A --snr S [--bfac 150] [--conv C.json] [--seed 1]
"""
import argparse
import json
import re
import struct
import sys

import numpy as np

KV, CS, FRACA = 300.0, 2.7, 0.1


def wavelength(kv):
    v = kv * 1e3
    return 12.2643 / np.sqrt(v * (1 + 0.978466e-6 * v))


def ctf2d(n, smpd, dfx, dfy, angast, sign=1.0, angsign=1.0):
    lam = wavelength(KV)
    f = np.fft.fftfreq(n, d=smpd)
    FX, FY = np.meshgrid(f, f)
    f2 = FX ** 2 + FY ** 2
    ang = np.arctan2(FY, FX)
    df = 0.5 * (dfx + dfy + np.cos(2 * (ang - angsign * np.radians(angast))) * (dfx - dfy)) * 1e4
    phase = np.pi * lam * f2 * (df - 0.5 * lam ** 2 * f2 * CS * 1e7) + np.arctan(FRACA / np.sqrt(1 - FRACA ** 2))
    return sign * np.sin(phase)


def apply_ctf(img, smpd, dfx, dfy, angast, bfac=0.0, sign=1.0, angsign=1.0, padded=False):
    """img (n x n, zero-padded to 2n here) or, with padded, a 2n x 2n signal; the n x n centre is returned."""
    if padded:
        p = img
        n = img.shape[0] // 2
    else:
        n = img.shape[0]
        p = np.zeros((2 * n, 2 * n))
        p[n // 2:n // 2 + n, n // 2:n // 2 + n] = img
    F = np.fft.fft2(p) * ctf2d(2 * n, smpd, dfx, dfy, angast, sign, angsign)
    if bfac > 0:
        f = np.fft.fftfreq(2 * n, d=smpd)
        FX, FY = np.meshgrid(f, f)
        F *= np.exp(-bfac * (FX ** 2 + FY ** 2) / 4.0)
    return np.real(np.fft.ifft2(F))[n // 2:n // 2 + n, n // 2:n // 2 + n]


def read_stack(path):
    with open(path, 'rb') as f:
        h = f.read(1024)
        nx, ny, nz, mode = struct.unpack('<4i', h[:16])
        nsym = struct.unpack('<i', h[92:96])[0]
        f.seek(1024 + nsym)
        return np.fromfile(f, '<f4', nx * ny * nz).reshape(nz, ny, nx).astype(np.float64), nsym


def read_ctf(oris, n):
    pat = {k: re.compile(r'(?:^| )' + k + r'=(\S+)') for k in ('dfx', 'dfy', 'angast')}
    out = []
    for i, line in enumerate(open(oris)):
        if i >= n:
            break
        out.append([float(pat[k].search(line).group(1)) for k in ('dfx', 'dfy', 'angast')])
    return np.array(out)


def check(a):
    ref, _ = read_stack(a.ctf)
    raw, _ = read_stack(a.noctf)
    ctf = read_ctf(a.oris, ref.shape[0])
    best = None
    for sign in (1.0, -1.0):
        for angsign in (1.0, -1.0):
            cc = []
            for i in range(ref.shape[0]):
                m = apply_ctf(raw[i], a.smpd, *ctf[i], 0.0, sign, angsign)
                x, y = m - m.mean(), ref[i] - ref[i].mean()
                cc.append((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))
            r = (float(np.mean(cc)), sign, angsign)
            print(f'CTF sign {sign:+.0f}, astigmatism angle sign {angsign:+.0f}: mean cc {r[0]:.4f}')
            best = r if best is None or r[0] > best[0] else best
    print(json.dumps({'cc': best[0], 'sign': best[1], 'angsign': best[2]}))


def gradient(n, smpd, rng):
    """An ice-thickness gradient of unit sd: a linear ramp or a smooth step (30-200 A wide) in a random direction."""
    g = (np.arange(n) - n // 2) * smpd
    X, Y = np.meshgrid(g, g)
    a = rng.uniform(0, 2 * np.pi)
    u = X * np.cos(a) + Y * np.sin(a)
    img = u if rng.uniform() < 0.5 else np.tanh((u - rng.uniform(-60, 60)) / rng.uniform(30, 200))
    img = img - img.mean()
    s = img.std()
    return img / s if s > 0 else img


def junk_signal(kind, n, smpd, amp, rng):
    g = (np.arange(n) - n // 2) * smpd
    X, Y = np.meshgrid(g, g)
    if kind == 'empty':
        return np.zeros((n, n))
    if kind == 'gradient':
        return gradient(n, smpd, rng) * amp
    if kind == 'aggregate':
        img = np.zeros((n, n))
        cx, cy = rng.uniform(-20, 20), rng.uniform(-20, 20)
        for _ in range(int(rng.integers(6, 21))):
            sg = rng.uniform(8, 20)
            img += rng.uniform(0.5, 1.5) * np.exp(-((X - cx) ** 2 + (Y - cy) ** 2) / (2 * sg * sg))
            step, ang = rng.uniform(12, 30), rng.uniform(0, 2 * np.pi)
            cx, cy = cx + step * np.cos(ang), cy + step * np.sin(ang)
        tex = np.real(np.fft.ifft2(np.fft.fft2(rng.normal(size=(n, n))) *
                                   np.exp(-(np.hypot(*np.meshgrid(np.fft.fftfreq(n, smpd), np.fft.fftfreq(n, smpd))) * 10.0) ** 2)))
        tex /= tex.std() or 1.0
        img = img * np.clip(1 + 0.4 * tex, 0, None)
    elif kind == 'edge':
        a = rng.uniform(0, np.pi)
        img = np.tanh((X * np.cos(a) + Y * np.sin(a) - rng.uniform(-40, 40)) / rng.uniform(3, 10))
    else:   # a dense sphere, its projection
        R = rng.uniform(20, 60)
        r2 = (X - rng.uniform(-20, 20)) ** 2 + (Y - rng.uniform(-20, 20)) ** 2
        img = 2 * np.sqrt(np.clip(R * R - r2, 0, None)) / R
    img = img - img.mean()
    s = img.std()
    return img * (amp / s) if s > 0 else img


def add(a):
    rng = np.random.default_rng(a.seed)
    prot, nsym = read_stack(a.stk)
    nprot, n = prot.shape[0], prot.shape[1]
    noise_sd = prot.std(axis=(1, 2))                       # at particle SNR << 1 an image's sd is its noise's
    conv = json.load(open(a.conv)) if a.conv else {'sign': 1.0, 'angsign': 1.0}
    lines = open(a.oris).read().splitlines()
    template = lines[0]
    kinds, imgs, new = [], [], []
    # protein particles on uneven ice: a gradient of 0.05-0.3 noise sd under a share of them
    pg = np.sort(rng.choice(nprot, size=int(round(a.protein_gradient_frac * nprot)), replace=False)) if a.protein_gradient_frac > 0 else np.array([], int)
    for i in pg:
        prot[i] += gradient(n, a.smpd, rng) * noise_sd[i] * rng.uniform(0.05, 0.3)
    for j in range(a.n):
        kind = ('empty', 'edge', 'blob', 'aggregate', 'gradient')[j % 5]
        sd = rng.choice(noise_sd)
        if kind == 'gradient':
            amp = sd * rng.uniform(0.1, 0.6)                     # an intensity ramp: against the noise, not the signal
        else:                                                    # the protein signal's sd is sqrt(snr) noise sd
            amp = sd * np.sqrt(a.snr) * rng.uniform(0.5, 3.0) * (2.0 if kind in ('blob', 'aggregate') else 1.0)
        df = rng.uniform(1.0, 2.5)
        ast = rng.uniform(0, 0.1)
        dfx, dfy, angast = df + ast, df - ast, rng.uniform(0, 180)
        if kind == 'edge':          # drawn on the padded grid: an edge continues past the box
            sig = apply_ctf(junk_signal(kind, 2 * n, a.smpd, amp, rng), a.smpd, dfx, dfy, angast, a.bfac,
                            conv['sign'], conv['angsign'], padded=True)
        else:
            sig = junk_signal(kind, n, a.smpd, amp, rng)
            if kind not in ('empty', 'gradient'):
                sig = apply_ctf(sig, a.smpd, dfx, dfy, angast, a.bfac, conv['sign'], conv['angsign'])
        imgs.append(sig + rng.normal(0, sd, size=(n, n)))
        line = template
        for k, v in (('dfx', dfx), ('dfy', dfy), ('angast', angast), ('e1', 0.0), ('e2', 0.0), ('e3', 0.0), ('x', 0.0), ('y', 0.0)):
            line = re.sub(r'(?:^| )' + k + r'=\S+', lambda m, k=k, v=v: (' ' if m.group(0).startswith(' ') else '') + f'{k}={v:.6f}', line)
        new.append(line)
        kinds.append(kind)
    with open(a.stk, 'r+b') as f:
        if len(pg):
            f.seek(1024 + nsym)
            f.write(prot.astype('<f4').tobytes())
            f.seek(0)
        h = bytearray(f.read(1024))
        struct.pack_into('<i', h, 8, nprot + a.n)
        struct.pack_into('<f', h, 48, (nprot + a.n) * a.smpd)
        f.seek(0)
        f.write(bytes(h))
        f.seek(0, 2)
        f.write(np.asarray(imgs, dtype='<f4').tobytes())
    with open(a.oris, 'a') as f:
        f.write('\n'.join(new) + '\n')
    json.dump({'nprot': nprot, 'njunk': a.n, 'kinds': kinds, 'protein_gradient': pg.tolist()}, open(a.kinds, 'w'))
    print(f'appended {a.n} junk particles (' + ', '.join(f'{kinds.count(k)} {k}' for k in ('empty', 'edge', 'blob', 'aggregate', 'gradient')) +
          f') after {nprot} protein particles, {len(pg)} of which got an ice gradient')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='mode', required=True)
    c = sub.add_parser('check')
    for k in ('ctf', 'noctf', 'oris'):
        c.add_argument('--' + k, required=True)
    c.add_argument('--smpd', type=float, required=True)
    d = sub.add_parser('add')
    for k in ('stk', 'oris', 'kinds'):
        d.add_argument('--' + k, required=True)
    d.add_argument('--n', type=int, required=True)
    d.add_argument('--smpd', type=float, required=True)
    d.add_argument('--bfac', type=float, default=150.0)
    d.add_argument('--snr', type=float, required=True)
    d.add_argument('--protein-gradient-frac', type=float, default=0.0)
    d.add_argument('--conv', default='')
    d.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    check(a) if a.mode == 'check' else add(a)


if __name__ == '__main__':
    main()
