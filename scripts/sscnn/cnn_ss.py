#!/usr/bin/env python3
"""A CNN that sorts 2D class averages into junk, secondary structure present, and likely protein (no visible
secondary structure).

Model: a residual CNN on the class average and its even and odd halves (3 channels, 160 px at 2 A; or the average
alone with --channels avg), full resolution in its first layer, five stride-2 stages, global average pooling and two
outputs:
  P(protein)                         trained on every class against its protein fraction (soft target)
  P(secondary structure | protein)   trained on protein classes only (label 1 against label 2)
from which junk = 1 - P(protein), secondary structure = P(protein) P(ss | protein), likely protein = the rest; the
predicted group is the largest of the three. Each group is weighted equally in the loss.
The same-object head (--pair-weight > 0, the default): from the same pooled features, an embedding of --embed numbers
per class and a small symmetric network on two embeddings (their absolute difference and their product) that gives
the log-odds that the two classes are projections of one 3D object. It is trained on pair batches, apart from the
batches of the two outputs above: --pair-objects objects, --pair-per protein classes of each, drawn from different
runs of the object (a full-resolution run PAIR_MAP_WEIGHT times as often as a low-passed or phase-randomised one);
the objects of an entry (the map and its composition variant, the map without its smallest chains) come together.
Only pairs of classes from different runs are trained on, so that a run's noise level says nothing about the answer,
and every class of a pair batch gets its own noise out to one radius, as class averages of one dataset share one
mask. Pairs of one object and pairs of two weigh the same, so a log-odds of 0 is a pair as likely under either.
The classes of a selection are grouped by those log-odds (cluster_same): groups are merged, the pair with the largest
mean log-odds first, while that mean is above 0, then each class goes to the group it agrees with most; the groups of
at least --min-group classes are the objects, and their number is the estimate of how many objects the selection holds.
Training: AdamW, linear warm-up then cosine decay over a fixed number of epochs (no epoch is chosen on validation
data), augmentation by the 8 rotations and mirrors of the square, shifts of up to 4 px and swapping the halves, and
two made from each class's own noise (even - odd)/2, its spectrum and radial profile:
  fewer particles   (--aug-noise 0.5 of the classes) independent noise added to each half as if the class had a
                    fraction f of its particles, f log-uniform in [--aug-noise-min 0.05, 1]
  background        (--aug-bg 0.5) noise at the class's own level added outside its mask, out to a random radius up
                    to the whole box, as in unmasked class averages
then all three channels scaled again as cnn_data.normalise does.
Evaluation averages the logits over the 8 rotations and mirrors.

Subcommands:
  train    cross-validation over --folds folds of whole entries (proteins), so a protein is never in both training
           and validation; then a final model on all classes with the same settings. Writes to --out: model.pt (the
           final model), cv_predictions.tsv (every class predicted by the fold that did not train on it), cv_report.txt
           and cv_report.html (metrics, per-fold and per-entry spread, breakdown by run kind and junk kind, galleries of
           the errors), cv_curves.tsv (training and validation loss per epoch and fold), train.log.
           With the same-object head, per fold on its held-out protein classes: the pairs from different runs (same
           object against unrelated proteins and against the same complex with a part missing; unrelated pairs called
           the same by similarity of size and of noise), and --mixtures made-up selections of 1 to 4 held-out objects
           from their full-resolution runs, grouped as predict groups them: the estimated against the true number
           of objects and the adjusted Rand index of the grouping (cv_mixtures.tsv).
           --folds 0 trains the final model only; --no-final runs the cross-validation only; --keep-folds keeps every
           fold's model (cv_fold<k>.pt, readable by predict) and, with the same-object head, the log-odds of all pairs
           of its held-out protein classes (cv_same_fold<k>.npz: ix, the classes' rows in the data, and L); --split run makes folds of
           runs instead of entries (only for testing the mechanics on one entry: it leaks the protein's shape).
  predict  a model on a class-average stack (resampled to the model's pixel size and box), optionally against labels
           from ss_trainer.py (labels.json: yes = secondary structure visible, no = not) and with SIMPLE's class document
           (--cls: each class's population and resolution, and the particles in the classes kept); writes a TSV, an
           HTML page and a JSON record of the prediction (beside the TSV). A model with the same-object head also
           groups the classes not called junk into objects (--same-prior, --min-group): the number of objects, each
           class's object (0: in none) and its mean probability of being the same object as that object's classes.
  summary  one page over a whole run: the simulated set (entries, their status, runs per kind), the training data,
           the cross-validation and every prediction in --pred-dir, with links to the detailed pages.

Usage:
  python -I cnn_ss.py train --data DATA_DIR --out RUN_DIR [--folds 5] [--epochs 40] [--batch 32] [--lr 1e-3]
                            [--width 32] [--channels avg+halves] [--device auto] [--nthr 0]
                            [--pair-weight 1] [--embed 64] [--pair-objects 8] [--pair-per 4] [--mixtures 200]
                            [--no-final] [--keep-folds]
  python -I cnn_ss.py predict --model RUN_DIR/model.pt --stk cavgs.mrc [--labels labels.json] [--cls classdoc.txt]
                              --out preds.tsv [--html page.html] [--same-prior 0.5] [--min-group 2]
  python -I cnn_ss.py summary --model-dir RUN_DIR [--set SET_DIR] [--pred-dir DIR] [--out summary.html]
DATA_DIR comes from cnn_data.py. Needs numpy and PyTorch (python3 sscnn.py setup makes them).
"""
import argparse
import base64
import html
import json
import math
import os
import re
import sys
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ss_trainer as T   # noqa: E402
from cnn_data import GROUPS, NAME, normalise, resample   # noqa: E402

SHORT = ('junk', 'ss', 'likely')
SHIFT = 4
FULL_KINDS = ('map', 'sub')   # the runs at full resolution: an entry's map and its composition variant
PAIR_MAP_WEIGHT = 3.0         # a pair batch draws a full-resolution run this many times as often as a variant's
SURFACE, TEXT1, TEXT2, HAIR = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df'


# ------------------------------------------------------------------ model
def gn(c):
    return nn.GroupNorm(8, c)


class Block(nn.Module):
    def __init__(self, cin, cout, stride):
        super().__init__()
        self.c1, self.n1 = nn.Conv2d(cin, cout, 3, stride, 1, bias=False), gn(cout)
        self.c2, self.n2 = nn.Conv2d(cout, cout, 3, 1, 1, bias=False), gn(cout)
        self.skip = None if cin == cout and stride == 1 else nn.Sequential(nn.Conv2d(cin, cout, 1, stride, bias=False), gn(cout))

    def forward(self, x):
        y = self.n2(self.c2(F.relu(self.n1(self.c1(x)))))
        return F.relu(y + (x if self.skip is None else self.skip(x)))


class Net(nn.Module):
    def __init__(self, cin=3, width=32, dropout=0.3, embed=0):
        super().__init__()
        w = width
        self.stem = nn.Sequential(nn.Conv2d(cin, w, 3, 1, 1, bias=False), gn(w), nn.ReLU())   # full resolution
        ch = [w, 2 * w, 4 * w, 4 * w, 8 * w, 8 * w]
        self.body = nn.Sequential(*[Block(ch[i], ch[i + 1], 2) for i in range(5)])          # 160 -> 5 px
        self.drop = nn.Dropout(dropout)
        self.head = nn.Linear(ch[-1], 2)       # logits: protein; secondary structure given protein
        # the same-object head (embed > 0), made last: the layers above start from the same weights without it
        self.embed = nn.Linear(ch[-1], embed) if embed else None
        self.pair = nn.Sequential(nn.Linear(2 * embed, embed), nn.ReLU(), nn.Linear(embed, 1)) if embed else None

    def features(self, x):
        return self.body(self.stem(x)).mean((2, 3))

    def forward(self, x):
        return self.head(self.drop(self.features(x)))

    def pair_logits(self, ea, eb):
        """The log-odds that two classes are one object, for every embedding of ea (n, d) with every one of eb (m, d):
        (n, m). Symmetric in the two classes."""
        u, v = ea[:, None, :], eb[None, :, :]
        return self.pair(torch.cat([(u - v).abs(), u * v], -1)).squeeze(-1)


def group_probs(lg):
    pp, ps = 1 / (1 + np.exp(-lg[:, 0])), 1 / (1 + np.exp(-lg[:, 1]))
    return np.stack([1 - pp, pp * ps, pp * (1 - ps)], 1)



# ------------------------------------------------------------------ data and training
def load_data(d):
    x = np.load(os.path.join(d, 'x.npy'), mmap_mode='r')
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'meta.tsv'))]
    meta = [dict(zip(rows[0], r)) for r in rows[1:]]
    return x, meta, json.load(open(os.path.join(d, 'info.json')))


def pick_device(want):
    if want != 'auto':
        return torch.device(want)
    if torch.cuda.is_available():
        return torch.device('cuda')
    if getattr(torch.backends, 'mps', None) and torch.backends.mps.is_available():
        return torch.device('mps')
    return torch.device('cpu')


_RINGS = {}


def rings(n):
    """Integer radius of every pixel of an n x n image, and the pixel count per radius."""
    if n not in _RINGS:
        g = torch.arange(n) - n // 2
        ri = torch.sqrt(g[:, None].float() ** 2 + g[None, :].float() ** 2).round().long()
        _RINGS[n] = (ri, torch.bincount(ri.flatten()).float(), (ri < n / 2))
    return _RINGS[n]


def unit_noise(D, gen):
    """A noise image with D's power spectrum (random phases), of unit standard deviation."""
    mag = torch.fft.rfft2(D).abs()
    ph = torch.rand(mag.shape, generator=gen) * (2 * math.pi)
    N = torch.fft.irfft2(torch.polar(mag, ph), s=D.shape)
    return N / (N.std() + 1e-12)


def noise_rms(v):
    """A class's noise (even - odd)/2 and its rms per radius."""
    ri, cnt, _ = rings(v.shape[-1])
    D = 0.5 * (v[1] - v[2])                                 # the noise of the average
    return D, torch.sqrt(torch.bincount(ri.flatten(), weights=(D ** 2).flatten(), minlength=len(cnt)) / cnt.clamp(min=1))


def mask_radius(rms, n):
    """The radius (pixels) where a masked class's noise stops, below a quarter of its level (None: it does not), and
    that level."""
    level = rms[2:n // 4].median()
    out = torch.nonzero((rms < 0.25 * level) & (torch.arange(len(rms)) > n // 8))
    return (float(out[0]) if len(out) else None), level


def common_radius(xb, gen):
    """One radius for the background noise of every class of a batch, between the widest mask among them and the whole
    box (None: no class is masked): the classes then end at one radius, as those of one dataset do."""
    n = xb.shape[-1]
    r = [mask_radius(noise_rms(v)[1], n)[0] for v in xb]
    r = [x for x in r if x is not None]
    return max(r) + 8 + (0.72 * n - max(r) - 8) * float(torch.rand(1, generator=gen)) if r else None


def noise_aug(v, gen, a, r_out=None):
    """The fewer-particles and background augmentations of one class (3 channels: average, even, odd); with r_out, the
    background noise always, out to that radius."""
    n = v.shape[-1]
    ri, cnt, inner = rings(n)
    avg, ev, od = v[0].clone(), v[1].clone(), v[2].clone()
    D, rms = noise_rms(v)
    if rms.max() <= 0:
        return v
    if torch.rand(1, generator=gen) < a.aug_noise:
        lo = math.log(a.aug_noise_min)
        f = math.exp(lo + (0 - lo) * float(torch.rand(1, generator=gen)))
        amp = math.sqrt(2 * (1 / f - 1))                    # per half: the average's noise variance grows by 1/f
        env = rms[ri]
        add_e, add_o = amp * unit_noise(D, gen) * env, amp * unit_noise(D, gen) * env
        ev, od, avg = ev + add_e, od + add_o, avg + 0.5 * (add_e + add_o)
    if r_out is not None or torch.rand(1, generator=gen) < a.aug_bg:
        r_mask, level = mask_radius(rms, n)
        if r_mask is not None:                              # a masked class: where its noise stops
            if r_out is None:
                r_out = r_mask + 8 + (0.72 * n - r_mask - 8) * float(torch.rand(1, generator=gen))
            rf = ri.float()
            w = ((rf - r_mask) / 4).clamp(0, 1) * ((r_out - rf) / 4).clamp(0, 1)
            add_e, add_o = level * unit_noise(D, gen) * w, level * unit_noise(D, gen) * w
            ev, od, avg = ev + add_e, od + add_o, avg + 0.5 * (add_e + add_o)
    m, s = avg[inner].mean(), avg[inner].std()
    s = s if s > 0 else 1.0
    return torch.stack([(avg - m) / s, (ev - m) / s, (od - m) / s])


def augment(xb, gen, a, r_out=None):
    out = torch.empty_like(xb)
    for i in range(len(xb)):
        v = xb[i]
        if v.shape[0] == 3 and (a.aug_noise > 0 or a.aug_bg > 0 or r_out is not None):
            v = noise_aug(v, gen, a, r_out)
        v = torch.rot90(v, int(torch.randint(4, (1,), generator=gen)), (1, 2))
        if torch.rand(1, generator=gen) < 0.5:
            v = torch.flip(v, (2,))
        if v.shape[0] == 3 and torch.rand(1, generator=gen) < 0.5:
            v = v[[0, 2, 1]]                                     # the halves are interchangeable
        dy, dx = torch.randint(-SHIFT, SHIFT + 1, (2,), generator=gen).tolist()
        out[i] = torch.roll(v, (dy, dx), (1, 2))
    return out


def noise_statistics(xb):
    n = xb.shape[-1]
    ri, cnt, _ = (v.to(xb.device) for v in rings(n))
    D = 0.5 * (xb[:, 1] - xb[:, 2])
    sums = torch.zeros((len(xb), len(cnt)), device=xb.device)
    sums.scatter_add_(1, ri.flatten().expand(len(xb), -1), D.square().flatten(1))
    return (sums / cnt.clamp(min=1)).sqrt(), torch.fft.rfft2(D).abs()


def cache_gpu_data(X, device, batch=256):
    """Keep classes and their invariant noise statistics on the GPU."""
    X = X.to(device)
    n = X.shape[-1]
    rms = torch.empty((len(X), len(rings(n)[1])), device=device)
    mag = torch.empty((len(X), n, n // 2 + 1), device=device)
    for i in range(0, len(X), batch):
        rms[i:i + batch], mag[i:i + batch] = noise_statistics(X[i:i + batch].float())
    return X, (rms, mag)


def augment_gpu(xb, gen, a, common=False, stats=None):
    """Batched CUDA augmentation, including the shared background radius of a pair batch."""
    b, channels, n, _ = xb.shape
    device = xb.device
    ri, cnt, inner = (v.to(device) for v in rings(n))
    if channels == 3 and (a.aug_noise > 0 or a.aug_bg > 0 or common):
        rms, mag = noise_statistics(xb) if stats is None else stats
        active = rms.amax(1) > 0
        level = rms[:, 2:n // 4].median(dim=1).values
        radii = torch.arange(len(cnt), device=device)
        candidates = (rms < 0.25 * level[:, None]) & (radii > n // 8)
        r_mask = torch.where(candidates, radii, len(cnt)).amin(1)
        masked = r_mask < len(cnt)
        rand = lambda: torch.rand(b, device=device, generator=gen)
        if a.aug_noise > 0:
            use_noise = (rand() < a.aug_noise) & active
            fraction = torch.exp(math.log(a.aug_noise_min) * (1 - rand()))
            amp = (2 * (1 / fraction - 1)).sqrt() * use_noise
        else:
            amp = torch.zeros(b, device=device)
        use_bg = (rand() < a.aug_bg) & active & masked
        if common:
            has_mask = masked.any()
            widest = torch.where(masked, r_mask, 0).amax()
            shared = widest + 8 + (0.72 * n - widest - 8) * torch.rand((), device=device, generator=gen)
            r_out = torch.where(has_mask, shared, r_mask + 8 + (0.72 * n - r_mask - 8) * rand())
            use_bg = torch.where(has_mask, active & masked, use_bg)
        else:
            r_out = r_mask + 8 + (0.72 * n - r_mask - 8) * rand()
        rf = ri.float()
        window = ((rf[None] - r_mask[:, None, None]) / 4).clamp(0, 1)
        window *= ((r_out[:, None, None] - rf[None]) / 4).clamp(0, 1)
        env = amp[:, None, None] * rms[:, ri]
        bg = (level * use_bg)[:, None, None] * window
        phases = torch.rand((4, *mag.shape), device=device, generator=gen) * (2 * math.pi)
        noise = torch.fft.irfft2(torch.polar(mag.unsqueeze(0).expand_as(phases), phases), s=(n, n))
        noise = noise / (noise.flatten(2).std(dim=2)[:, :, None, None] + 1e-12)
        add_e = env * noise[0] + bg * noise[2]
        add_o = env * noise[1] + bg * noise[3]
        avg = xb[:, 0] + 0.5 * (add_e + add_o)
        ev, od = xb[:, 1] + add_e, xb[:, 2] + add_o
        mean = avg[:, inner].mean(1)
        std = avg[:, inner].std(1)
        std = torch.where(std > 0, std, 1)
        augmented = (torch.stack((avg, ev, od), 1) - mean[:, None, None, None]) / std[:, None, None, None]
        if a.aug_noise == 0 and a.aug_bg == 0:
            active = active & masked.any()
        xb = torch.where(active[:, None, None, None], augmented, xb)

    rotation = torch.randint(4, (b,), device=device, generator=gen)
    flip = torch.rand(b, device=device, generator=gen) < 0.5
    swap = torch.rand(b, device=device, generator=gen) < 0.5
    shift = torch.randint(-SHIFT, SHIFT + 1, (b, 2), device=device, generator=gen)
    y = (torch.arange(n, device=device)[None, :, None] - shift[:, 0, None, None]) % n
    x = (torch.arange(n, device=device)[None, None, :] - shift[:, 1, None, None]) % n
    x = torch.where(flip[:, None, None], n - 1 - x, x)
    y, x = y.expand(-1, n, n), x.expand(-1, n, n)
    k = rotation[:, None, None]
    src_y = torch.where(k == 0, y, torch.where(k == 1, x, torch.where(k == 2, n - 1 - y, n - 1 - x)))
    src_x = torch.where(k == 0, x, torch.where(k == 1, n - 1 - y, torch.where(k == 2, n - 1 - x, y)))
    out = xb.flatten(2).gather(2, (src_y * n + src_x).flatten(1)[:, None].expand(-1, channels, -1)).reshape_as(xb)
    if channels == 3:
        out = torch.where(swap[:, None, None, None], out[:, [0, 2, 1]], out)
    return out


def d4(x):
    for k in range(4):
        r = torch.rot90(x, k, (2, 3))
        yield r
        yield torch.flip(r, (3,))


def autocast(device):
    if device.type == 'cuda' and torch.cuda.is_bf16_supported():
        return torch.autocast('cuda', dtype=torch.bfloat16)
    return torch.autocast(device.type, enabled=False)


@torch.no_grad()
def logits_of(model, X, idx, device, bs, tta, nch=None):
    model.eval()
    out = []
    for i in range(0, len(idx), bs):
        xb = X[idx[i:i + bs]].to(device).float()[:, :nch]
        with autocast(device):
            lg = torch.stack([model(v) for v in d4(xb)]).mean(0) if tta else model(xb)
        out.append(lg.float().cpu())
    return torch.cat(out).numpy() if out else np.zeros((0, 2))


def loss_fn(lg, pf, lab, w):
    lp = F.binary_cross_entropy_with_logits(lg[:, 0], pf, reduction='none')
    ls = F.binary_cross_entropy_with_logits(lg[:, 1], (lab == 1).float(), reduction='none') * (lab > 0).float()
    return ((lp + ls) * w).sum() / w.sum()


def eval_loss(lg, pf, lab, w):
    t = lambda v: torch.as_tensor(np.asarray(v), dtype=torch.float32)   # noqa: E731
    return float(loss_fn(t(lg), t(pf), t(lab), t(w))) if len(lg) else float('nan')


def group_weights(lab, idx):
    n = np.array([(lab[idx] == k).sum() for k in range(3)], float)
    wk = np.where(n > 0, len(idx) / (3 * np.maximum(n, 1)), 0.0)
    return wk[lab]


def pair_meta(meta):
    """Per class, as integers: its object (the 3D object its run's particles are projections of; the entry in data
    collected before the composition runs), its entry and its run; whether its run is at full resolution; its
    noise per pixel (as a 150 A particle's SNR) and its particle's diameter."""
    ids = lambda v: np.unique(np.array(v), return_inverse=True)[1]   # noqa: E731
    return {'obj': ids([m.get('object') or m['entry'] for m in meta]), 'entry': ids([m['entry'] for m in meta]),
            'run': ids([m['run'] for m in meta]), 'full': np.array([m['kind'] in FULL_KINDS for m in meta]),
            'snr': np.array([float(m.get('snr_px') or m['snr'] or 'nan') for m in meta]),
            'diam': np.array([float(m.get('diam_A') or 'nan') for m in meta]), 'real': is_real(meta)}


def is_real(meta):
    """Per class, whether it is a real class average with a label given by hand (cnn_data.py --labels): its 3D object
    is not known, so it takes no part in the same-object head."""
    return np.array([m['kind'] == 'real' for m in meta])


class PairSampler:
    """Pair batches for the same-object head from the protein classes among tr: whole entries at random until
    a.pair_objects objects (an entry's map and its composition variant come together), a.pair_per classes of each,
    from different runs of the object as far as it has them, a full-resolution run PAIR_MAP_WEIGHT times as likely to
    be drawn as a variant's. An object needs protein classes in two runs."""

    def __init__(self, pm, lab, tr, a):
        self.rng = np.random.default_rng(a.seed)
        self.nobj, self.per = a.pair_objects, a.pair_per
        runs, self.w, entry = {}, {}, {}
        for i in tr[(lab[tr] > 0) & ~pm['real'][tr]]:
            runs.setdefault(int(pm['obj'][i]), {}).setdefault(int(pm['run'][i]), []).append(i)
            self.w[int(pm['run'][i])] = PAIR_MAP_WEIGHT if pm['full'][i] else 1.0
            entry[int(pm['obj'][i])] = int(pm['entry'][i])
        self.runs = {o: {r: np.array(ix) for r, ix in d.items()} for o, d in runs.items() if len(d) > 1}
        self.by_entry = {}
        for o in sorted(self.runs):
            self.by_entry.setdefault(entry[o], []).append(o)
        self.entries = sorted(self.by_entry)

    def batch(self):
        """The classes of a pair batch, their objects and their runs; None with fewer than two objects."""
        if len(self.runs) < 2:
            return None
        objs = []
        for e in self.rng.permutation(len(self.entries)):
            objs += self.by_entry[self.entries[e]]
            if len(objs) >= self.nobj:
                break
        idx, obj, run = [], [], []
        for o in objs[:self.nobj]:
            rs = list(self.runs[o])
            order = np.argsort(-self.rng.random(len(rs)) ** (1 / np.array([self.w[r] for r in rs])))   # weighted, no repeats
            take = np.bincount(np.arange(self.per) % len(rs), minlength=len(rs))    # classes of the first run, the second, ...
            for k, c in zip(order, take):
                pick = self.rng.choice(self.runs[o][rs[k]], min(int(c), len(self.runs[o][rs[k]])), replace=False)
                idx += pick.tolist()
                obj += [o] * len(pick)
                run += [rs[k]] * len(pick)
        return np.array(idx), torch.tensor(obj), torch.tensor(run)


def pair_loss(lq, obj, run):
    """Cross-entropy of the same-object log-odds lq (n, n) over the pairs of classes from different runs; the pairs of
    one object and the pairs of two objects weigh the same."""
    i, j = torch.triu_indices(len(obj), len(obj), 1, device=lq.device)
    ok = run[i] != run[j]
    y, l = (obj[i] == obj[j]).float(), lq[i, j]
    positive = (y * ok).sum()
    negative = ((1 - y) * ok).sum()
    w = torch.where(y > 0, 0.5 / positive.clamp(min=1), 0.5 / negative.clamp(min=1)) * ok
    return (F.binary_cross_entropy_with_logits(l, y, reduction='none') * w).sum() / w.sum().clamp(min=1e-12)


def train_model(X, lab, pf, tr, va, a, device, log, tag, pm=None, noise_cache=None):
    """One model trained on tr for a.epochs; validation loss per epoch on va (no augmentation, no averaging). With pm
    (pair_meta), the same-object head is trained as well, on a pair batch per step."""
    torch.manual_seed(a.seed)
    gen = torch.Generator().manual_seed(a.seed)
    gen_p = torch.Generator().manual_seed(a.seed + 1)       # the pair batches' augmentation: gen's draws stay as without them
    gpu_gen = torch.Generator(device=device).manual_seed(a.seed) if a.gpu_augment else None
    gpu_gen_p = torch.Generator(device=device).manual_seed(a.seed + 1) if a.gpu_augment else None
    sampler = PairSampler(pm, lab, tr, a) if pm is not None else None
    if sampler and len(sampler.runs) < 2:                   # too few objects among tr: a model without the head
        sampler = None
    nch = 1 if a.channels == 'avg' else 3
    model = Net(nch, a.width, a.dropout, a.embed if sampler else 0).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=a.wd)
    spe = math.ceil(len(tr) / a.batch)
    total, warm = a.epochs * spe, max(1, spe)
    sched = torch.optim.lr_scheduler.LambdaLR(
        opt, lambda s: (s + 1) / warm if s < warm else 0.5 * (1 + math.cos(math.pi * (s - warm) / max(1, total - warm))))
    w_all = group_weights(lab, tr)
    labt, pft, wt = torch.as_tensor(lab), torch.as_tensor(pf, dtype=torch.float32), torch.as_tensor(w_all, dtype=torch.float32)
    wva = group_weights(lab, va) if len(va) else None
    curve = []
    for ep in range(a.epochs):
        model.train()
        t0 = time.time()
        perm = tr[torch.randperm(len(tr), generator=gen).numpy()]
        tot = torch.zeros((), dtype=torch.float64, device=device)
        totp = torch.zeros_like(tot)
        nb = 0
        for i in range(0, len(perm), a.batch):
            b = perm[i:i + a.batch]
            if len(b) < 2:
                continue
            batch_stats = tuple(v[b] for v in noise_cache) if noise_cache is not None else None
            xb = (augment_gpu(X[b].to(device).float(), gpu_gen, a, stats=batch_stats) if a.gpu_augment
                  else augment(X[b].float(), gen, a).to(device))[:, :nch]
            pb = sampler.batch() if sampler else None
            if pb is not None:                                        # the pair batch, behind the batch
                xp = X[pb[0]]
                pair_stats = tuple(v[pb[0]] for v in noise_cache) if noise_cache is not None else None
                xp = (augment_gpu(xp.to(device).float(), gpu_gen_p, a, common=True, stats=pair_stats) if a.gpu_augment
                      else augment(xp.float(), gen_p, a, common_radius(xp.float(), gen_p)).to(device))
                xb = torch.cat([xb, xp[:, :nch]])
            with autocast(device):
                f = model.drop(model.features(xb))
                lg = model.head(f[:len(b)])
                lq = model.pair_logits(*[model.embed(f[len(b):])] * 2) if pb is not None else None
            loss = loss_fn(lg.float(), pft[b].to(device), labt[b].to(device), wt[b].to(device))
            lpair = pair_loss(lq.float(), pb[1].to(device), pb[2].to(device)) if pb is not None else None
            opt.zero_grad(set_to_none=True)
            (loss if lpair is None else loss + a.pair_weight * lpair).backward()
            opt.step()
            sched.step()
            tot += loss.detach()
            if lpair is not None:
                totp += lpair.detach()
            nb += 1
        vl = float('nan')
        if len(va) and ((ep + 1) % a.eval_every == 0 or ep + 1 == a.epochs):
            vl = eval_loss(logits_of(model, X, va, device, a.batch * 2, False, nch), pf[va], lab[va], wva[va])
        train_loss, pair_loss_mean = (tot / max(nb, 1)).item(), (totp / max(nb, 1)).item()
        curve.append((tag, ep + 1, train_loss, vl))
        log(f'{tag} epoch {ep + 1:3d}/{a.epochs}: train loss {train_loss:.4f}, '
            + (f'same-object loss {pair_loss_mean:.4f}, ' if sampler else '')
            + f'validation loss {vl:.4f}, {time.time() - t0:.1f} s')
    return model, curve, nch


# ------------------------------------------------------------------ same object: log-odds, grouping, evaluation
MIX_CLASSES = (5, 20)     # classes an object gives a made-up selection (fewer when it has fewer)
MIX_OBJECTS = 4           # objects of a made-up selection at most


@torch.no_grad()
def embeds_of(model, X, idx, device, bs, nch=None):
    """The same-object embeddings of the classes idx under each of the 8 rotations and mirrors: (8, len(idx), d)."""
    model.eval()
    out = []
    for i in range(0, len(idx), bs):
        xb = X[idx[i:i + bs]].to(device).float()[:, :nch]
        with autocast(device):
            out.append(torch.stack([model.embed(model.features(v)) for v in d4(xb)]).float())
    return torch.cat(out, 1)


@torch.no_grad()
def logits_and_embeds_of(model, X, idx, keep, device, bs, nch=None):
    """Eight-way logits for idx and embeddings for its selected rows, sharing the feature passes."""
    model.eval()
    logits, embeds = [], []
    for i in range(0, len(idx), bs):
        xb = X[idx[i:i + bs]].to(device).float()[:, :nch]
        selected = torch.as_tensor(np.flatnonzero(keep[i:i + bs]), device=device)
        lg, em = [], []
        with autocast(device):
            for v in d4(xb):
                features = model.features(v)
                lg.append(model.head(model.drop(features)))
                if len(selected):
                    em.append(model.embed(features.index_select(0, selected)))
        logits.append(torch.stack(lg).mean(0).float().cpu())
        if em:
            embeds.append(torch.stack(em).float())
    return torch.cat(logits).numpy(), torch.cat(embeds, 1)


@torch.no_grad()
def same_logits(model, E, chunk=256):
    """The log-odds that two classes are one object, for every pair of the classes of E (embeds_of): the pair head
    averaged over the 8 rotations and mirrors, each applied to both classes. (n, n), symmetric."""
    model.eval()
    n = E.shape[1]
    L = torch.zeros(n, n)
    for k in range(E.shape[0]):
        for i in range(0, n, chunk):
            L[i:i + chunk] += model.pair_logits(E[k, i:i + chunk], E[k]).float().cpu()
    L = (L / E.shape[0]).numpy().astype(np.float64)
    return 0.5 * (L + L.T)


def cluster_same(L, min_group=2):
    """Classes grouped into objects by their pairwise same-object log-odds L (n, n; symmetric), so as to make the sum
    of the log-odds within groups large. The two groups with the largest mean log-odds between their classes are
    merged while that mean is above 0 (every class starts as its own group); then, class by class until none moves, a
    class goes to the group that raises the sum most, or stands alone when its own group lowers it and no group raises
    it. Returns each class's object (1, 2, ... by falling number of classes; 0: in no group of at least min_group
    classes) and the number of objects."""
    n = len(L)
    if n == 0:
        return np.zeros(0, int), 0
    S = np.array(L, float)
    np.fill_diagonal(S, 0.0)
    L0 = S.copy()
    lab, size, alive = np.arange(n), np.ones(n), np.ones(n, bool)
    while alive.sum() > 1:
        M = S / np.outer(size, size)
        M[~alive], M[:, ~alive] = -np.inf, -np.inf
        np.fill_diagonal(M, -np.inf)
        g, h = np.unravel_index(np.argmax(M), M.shape)
        if not M[g, h] > 0:
            break
        S[g] += S[h]
        S[:, g] += S[:, h]
        S[g, g] = 0.0
        size[g] += size[h]
        alive[h] = False
        lab[lab == h] = g
    for _ in range(50):                                     # every move raises the sum, so this ends
        moved = False
        for i in range(n):
            ids = np.unique(lab)
            tot = np.array([L0[i, lab == g].sum() for g in ids])               # with each group; L0[i, i] is 0
            own, best = tot[ids == lab[i]][0], int(np.argmax(tot))
            if tot[best] > max(own, 0.0) + 1e-9 and ids[best] != lab[i]:
                lab[i], moved = ids[best], True
            elif own < -1e-9 and tot[best] <= 0:
                lab[i], moved = lab.max() + 1, True
        if not moved:
            break
    ids, cnt = np.unique(lab, return_counts=True)
    keep = [g for g, c in sorted(zip(ids, cnt), key=lambda t: (-t[1], t[0])) if c >= min_group]
    out = np.zeros(n, int)
    for k, g in enumerate(keep):
        out[lab == g] = k + 1
    return out, len(keep)


def object_support(L, objects):
    """Per class, the mean probability of being the same object as the other classes of its object; for a class in
    none, the largest such mean over the objects (nan without objects)."""
    P = 1 / (1 + np.exp(-L))
    out = np.full(len(L), np.nan)
    for i in range(len(L)):
        others = np.arange(len(L)) != i
        v = [P[i, (objects == g) & others].mean() for g in ((objects[i],) if objects[i] else range(1, objects.max() + 1))
             if ((objects == g) & others).any()]
        if v:
            out[i] = max(v)
    return out


def rank_auc(pos, neg):
    """The AUC of pos against neg by ranks (ties count half): T.auc for sets too large for its table of all pairs."""
    if len(pos) == 0 or len(neg) == 0:
        return float('nan')
    _, inv, cnt = np.unique(np.concatenate([pos, neg]), return_inverse=True, return_counts=True)
    rank = (np.cumsum(cnt) - cnt)[inv] + (cnt[inv] + 1) / 2
    return float((rank[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def adjusted_rand(u, v):
    """The adjusted Rand index of two groupings of the same classes (1: the same; about 0: as by chance)."""
    u, v = np.unique(u, return_inverse=True)[1], np.unique(v, return_inverse=True)[1]
    c2 = lambda x: (x * (x - 1) / 2).sum()   # noqa: E731
    tab = np.zeros((u.max() + 1, v.max() + 1))
    np.add.at(tab, (u, v), 1)
    both, su, sv, tot = c2(tab), c2(tab.sum(1)), c2(tab.sum(0)), len(u) * (len(u) - 1) / 2
    exp, top = su * sv / max(tot, 1), 0.5 * (su + sv)
    return 1.0 if top == exp else float((both - exp) / (top - exp))


PAIR_KINDS = ('same object', 'same complex, a part missing', 'unrelated')


def pair_sets(L, pm, ix):
    """The log-odds of the pairs of the classes ix (L their matrix) from different runs, and per pair: its kind
    (PAIR_KINDS), whether both classes are from full-resolution runs, whether their particles' diameters are within
    25%, and whether their runs' noise per pixel is within a factor of 2 (as SNR)."""
    i, j = np.triu_indices(len(ix), 1)
    ok = pm['run'][ix[i]] != pm['run'][ix[j]]
    i, j = i[ok], j[ok]
    gi, gj = ix[i], ix[j]
    kind = np.where(pm['obj'][gi] == pm['obj'][gj], 0, np.where(pm['entry'][gi] == pm['entry'][gj], 1, 2))
    ratio = lambda v: np.maximum(v[gi], v[gj]) / np.minimum(v[gi], v[gj])   # noqa: E731
    return {'l': L[i, j].astype(np.float32), 'kind': kind.astype(np.int8), 'full': pm['full'][gi] & pm['full'][gj],
            'size': ratio(pm['diam']) <= 1.25, 'noise': ratio(pm['snr']) <= 2.0}


def pair_metrics(p):
    """What the same-object head does on the pairs p (pair_sets): AUCs, and the share called the same (log-odds > 0)."""
    l, k = p['l'], p['kind']
    called = lambda s: float((l[s] > 0).mean()) if s.any() else float('nan')   # noqa: E731
    out = {}
    for name, sel in (('all', np.ones(len(l), bool)), ('full_resolution', p['full'])):
        s = [sel & (k == q) for q in range(3)]
        out[name] = {'pairs': [int(x.sum()) for x in s], 'auc_same_vs_unrelated': rank_auc(l[s[0]], l[s[2]]),
                     'auc_same_vs_part_missing': rank_auc(l[s[0]], l[s[1]]), 'called_same': [called(x) for x in s]}
    u = k == 2
    out['unrelated_called_same'] = {'similar_size': called(u & p['size']), 'other_size': called(u & ~p['size']),
                                    'similar_noise': called(u & p['noise']), 'other_noise': called(u & ~p['noise'])}
    return out


def mixtures(L, pm, ix, nmix, rng, min_group, fold):
    """nmix made-up selections from the classes ix (L their same-object log-odds): 1 to MIX_OBJECTS objects of
    different entries, or (half of those with two or more, where an entry has both) an entry's map and its composition
    variant among them; MIX_CLASSES classes of each object from its full-resolution runs; grouped by cluster_same.
    Per selection: fold, kind, objects, estimated objects, classes, adjusted Rand index."""
    obj, ent = pm['obj'][ix], pm['entry'][ix]
    pool, by_entry = {}, {}
    for o in np.unique(obj[pm['full'][ix]]):
        k = np.where((obj == o) & pm['full'][ix])[0]
        if len(k) >= MIX_CLASSES[0]:
            pool[o] = k
            by_entry.setdefault(ent[k[0]], []).append(o)
    ents, rows = sorted(by_entry), []
    for _ in range(nmix if ents else 0):
        nobj = int(rng.integers(1, min(MIX_OBJECTS, len(ents)) + 1))
        es = [ents[k] for k in rng.permutation(len(ents))[:nobj]]
        two = [e for e in es if len(by_entry[e]) > 1]
        if nobj > 1 and two and rng.random() < 0.5:
            e = two[int(rng.integers(len(two)))]
            objs, kind = by_entry[e][:2] + [by_entry[x][0] for x in es if x != e][:nobj - 2], 'a part missing'
        else:
            objs = [by_entry[e][int(rng.integers(len(by_entry[e])))] for e in es]
            kind = 'unrelated' if nobj > 1 else 'one object'
        sel, truth = [], []
        for q, o in enumerate(objs):
            k = rng.choice(pool[o], min(len(pool[o]), int(rng.integers(MIX_CLASSES[0], MIX_CLASSES[1] + 1))), replace=False)
            sel += k.tolist()
            truth += [q] * len(k)
        est, nest = cluster_same(L[np.ix_(sel, sel)], min_group)
        rows.append((fold, kind, nobj, nest, len(sel), adjusted_rand(truth, np.where(est > 0, est, -1 - np.arange(len(est))))))
    return rows


def mixture_metrics(rows):
    """The made-up selections by their true number of objects and by kind: how many, the share with the number
    estimated right, the mean estimate, the mean adjusted Rand index; and the table of true against estimated."""
    def line(sel):
        r = [x for x in rows if sel(x)]
        return {'selections': len(r), 'right': float(np.mean([x[2] == x[3] for x in r])) if r else float('nan'),
                'mean_estimated': float(np.mean([x[3] for x in r])) if r else float('nan'),
                'mean_adjusted_rand': float(np.mean([x[5] for x in r])) if r else float('nan')}
    nmax = max([x[3] for x in rows] + [MIX_OBJECTS])
    return {'by_objects': {str(k): line(lambda x, k=k: x[2] == k) for k in range(1, MIX_OBJECTS + 1)},
            'by_kind': {k: line(lambda x, k=k: x[1] == k) for k in ('one object', 'unrelated', 'a part missing')},
            'all': line(lambda x: True),
            'true_by_estimated': [[sum(1 for x in rows if x[2] == t and x[3] == e) for e in range(nmax + 1)]
                                  for t in range(1, MIX_OBJECTS + 1)]}


def same_object_tables(so):
    """The same-object results as tables (header, rows) for the reports."""
    pct = lambda v: 'n/a' if not np.isfinite(v) else f'{100 * v:.0f}'   # noqa: E731
    p, m = so['pairs'], so['mixtures']
    pairs = (['pairs from different runs'] + [f'{k} pairs' for k in ('same', 'part missing', 'unrelated')]
             + ['AUC same vs unrelated', 'AUC same vs part missing'] + [f'% {k} called same' for k in ('same', 'part missing', 'unrelated')],
             [[name] + q['pairs'] + [fmt(q['auc_same_vs_unrelated']), fmt(q['auc_same_vs_part_missing'])] + [pct(v) for v in q['called_same']]
              for name, q in (('all held-out protein classes', p['all']), ('both from full-resolution runs', p['full_resolution']))])
    u = p['unrelated_called_same']
    shortcut = (['unrelated pairs called same (%)', 'similar', 'other'],
                [['size (diameters within 25%)', pct(u['similar_size']), pct(u['other_size'])],
                 ['noise (noise per pixel within a factor 2, as SNR)', pct(u['similar_noise']), pct(u['other_noise'])]])
    row = lambda name, q: [name, q['selections'], pct(q['right']), fmt(q['mean_estimated'], 2), fmt(q['mean_adjusted_rand'], 2)]   # noqa: E731
    mix = (['made-up selections', 'selections', '% number right', 'mean estimated', 'mean adjusted Rand'],
           [row(f'{k} object' + ('s' if k != '1' else ''), q) for k, q in m['by_objects'].items()]
           + [row(f'kind: {k}', q) for k, q in m['by_kind'].items()] + [row('all', m['all'])])
    t = m['true_by_estimated']
    conf = (['true \\ estimated objects'] + [str(e) for e in range(len(t[0]))], [[k + 1] + r for k, r in enumerate(t)])
    return pairs, shortcut, mix, conf


SAME_NOTE = ('A pair is called the same when its log-odds are above 0. Classes of one dataset share a noise level and '
             'often a size: unrelated pairs called the same more often when similar in noise or size mean too few objects '
             'on real data. The selections are of true protein classes of held-out objects, from their full-resolution runs.')


def text_table(header, rows):
    w = [max(len(str(r[k])) for r in [header] + rows) for k in range(len(header))]
    return ['  ' + '  '.join(f'{str(v):<{w[k]}s}' if k == 0 else f'{str(v):>{w[k]}s}' for k, v in enumerate(r)) for r in [header] + rows]


# ------------------------------------------------------------------ metrics
def auc(pos, neg):
    return T.auc(pos, neg)


def metrics(P, lab):
    pred = P.argmax(1)
    conf = np.array([[int(((lab == i) & (pred == j)).sum()) for j in range(3)] for i in range(3)])
    rec = [conf[i, i] / conf[i].sum() if conf[i].sum() else float('nan') for i in range(3)]
    prec = [conf[i, i] / conf[:, i].sum() if conf[:, i].sum() else float('nan') for i in range(3)]
    pp = P[:, 1] + P[:, 2]
    ps = np.divide(P[:, 1], pp, out=np.zeros_like(pp), where=pp > 0)
    return {'n': int(len(lab)), 'confusion': conf.tolist(), 'recall': rec, 'precision': prec,
            'balanced_accuracy': float(np.nanmean(rec)), 'accuracy': float((pred == lab).mean()) if len(lab) else float('nan'),
            'auc_protein_vs_junk': auc(pp[lab > 0], pp[lab == 0]),
            'auc_ss_vs_likely': auc(ps[lab == 1], ps[lab == 2]),
            'log_loss': float(-np.mean(np.log(np.clip(P[np.arange(len(lab)), lab], 1e-7, 1)))) if len(lab) else float('nan')}


SNR_BANDS = ('< 0.003', '0.003-0.01', '>= 0.01')


def snr_band(m):
    if m['kind'] == 'real':                        # no known noise level: in no band
        return 'real'
    s = float(m.get('snr_px') or m['snr'])         # the noise per pixel as a 150 A particle's SNR (older data: snr)
    return SNR_BANDS[0] if s < 0.003 else (SNR_BANDS[1] if s < 0.01 else SNR_BANDS[2])


def stratum(m):
    if m['kind'] == 'real':
        return f'real, labelled {GROUPS[int(m["label"])].replace("_", " ")}'
    if int(m['label']) == 0:
        return f'junk class, mostly {m["junk_kind"] or "?"}' if m['junk_kind'] else 'junk class'
    kind = {'map': 'full map', 'sub': 'full map, a part missing'}.get(m['kind'], f'{m["kind"]}{m["cutoff"]}')
    return f'{kind}, SNR {snr_band(m)}'


def ss_auc_by_snr(P, lab, meta):
    """AUC of P(ss | protein), secondary structure against likely protein, within each particle-SNR band: well below
    the overall AUC means the network reads the noise level rather than the secondary structure."""
    pp = P[:, 1] + P[:, 2]
    ps = np.divide(P[:, 1], pp, out=np.zeros_like(pp), where=pp > 0)
    band = np.array([snr_band(m) for m in meta])
    out = []
    for b in SNR_BANDS:
        s, l = ps[(band == b) & (lab == 1)], ps[(band == b) & (lab == 2)]
        out.append((b, len(s), len(l), auc(s, l)))
    return out


def fmt(v, nd=3):
    return 'n/a' if v is None or (isinstance(v, float) and not np.isfinite(v)) else f'{v:.{nd}f}'


def report_lines(mt, title):
    c = np.array(mt['confusion'])
    out = [title, f'  classes {mt["n"]}; balanced accuracy {fmt(mt["balanced_accuracy"])}, accuracy {fmt(mt["accuracy"])}, '
                  f'log loss {fmt(mt["log_loss"])}',
           f'  AUC protein vs junk {fmt(mt["auc_protein_vs_junk"])}; AUC secondary structure vs likely protein (protein '
           f'classes) {fmt(mt["auc_ss_vs_likely"])}',
           '  confusion (rows: label, columns: predicted)   ' + '  '.join(f'{s:>7s}' for s in SHORT) + '   recall',
           ] + [f'  {GROUPS[i]:43s} ' + '  '.join(f'{c[i, j]:7d}' for j in range(3)) + f'   {fmt(mt["recall"][i], 2)}'
                for i in range(3)] + [
           '  precision' + ' ' * 35 + '  '.join(f'{fmt(p, 2):>7s}' for p in mt['precision'])]
    return out


# ------------------------------------------------------------------ reports
def thumb(img, size=96):
    return 'data:image/png;base64,' + base64.b64encode(T.png(np.asarray(img, np.float64), size)).decode()


VIEW_BAR = ('<div class="bar"><label>Brightness <input type="range" id="br" min="0.2" max="3" step="0.05" value="1">'
            '<span id="brv">1.00</span></label><label>Contrast <input type="range" id="ct" min="0.2" max="4" step="0.05" '
            'value="1"><span id="ctv">1.00</span></label><button id="rs">Reset</button></div>'
            '<script>(function(){var r=document.documentElement.style;'
            'function u(k,v){r.setProperty("--"+k,v);document.getElementById(k+"v").textContent=(+v).toFixed(2);}'
            '["br","ct"].forEach(function(k){var e=document.getElementById(k);e.oninput=function(){u(k,e.value);};});'
            'document.getElementById("rs").onclick=function(){["br","ct"].forEach(function(k){'
            'document.getElementById(k).value=1;u(k,1);});};})();</script>')


def page(title, body):
    return (f'<!doctype html><html><head><meta charset="utf-8"><title>{html.escape(title)}</title><style>'
            f'body{{background:{SURFACE};color:{TEXT1};font:14px/1.45 system-ui,sans-serif;margin:24px;max-width:1200px}}'
            f'h1{{font-size:20px}}h2{{font-size:16px;margin-top:28px}}p,.cap{{color:{TEXT2}}}'
            f'table{{border-collapse:collapse;margin:8px 0}}td,th{{border-bottom:1px solid {HAIR};padding:3px 10px;'
            f'text-align:right;font-variant-numeric:tabular-nums}}th{{color:{TEXT2};font-weight:600}}'
            f'td:first-child,th:first-child{{text-align:left}}.g{{display:flex;flex-wrap:wrap;gap:10px}}'
            f'.t{{width:96px}}.cap{{font-size:11px;line-height:1.25;margin-top:2px}}pre{{font-size:12px}}'
            f'img.cv{{filter:brightness(var(--br,1)) contrast(var(--ct,1))}}'
            f'.bar{{position:sticky;top:0;z-index:2;background:{SURFACE};border-bottom:1px solid {HAIR};padding:8px 0;'
            f'display:flex;gap:24px;align-items:center;color:{TEXT2}}}.bar label{{display:flex;gap:8px;align-items:center}}'
            f'.bar span{{min-width:2.6em;font-variant-numeric:tabular-nums;color:{TEXT1}}}'
            f'</style></head><body><h1>{html.escape(title)}</h1>{VIEW_BAR}{body}</body></html>')


def table(header, rows):
    return ('<table><tr>' + ''.join(f'<th>{html.escape(h)}</th>' for h in header) + '</tr>'
            + ''.join('<tr>' + ''.join(f'<td>{html.escape(str(v))}</td>' for v in r) + '</tr>' for r in rows) + '</table>')


def tile(img, cap, tip):
    return (f'<div class="t"><img class="cv" src="{thumb(img)}" width="96" height="96" title="{html.escape(tip)}" '
            f'style="display:block;border-radius:3px"><div class="cap">{cap}</div></div>')


def cv_html(path, title, intro, mt, folds_rows, entry_rows, strata_rows, X, meta, P, lab, ngal, snr_line='', so=None):
    pred = P.argmax(1)
    c = np.array(mt['confusion'])
    body = f'<p>{html.escape(intro)}</p>'
    body += table(['label \\ predicted'] + list(GROUPS) + ['recall'],
                  [[GROUPS[i]] + [int(c[i, j]) for j in range(3)] + [fmt(mt['recall'][i], 2)] for i in range(3)]
                  + [['precision'] + [fmt(p, 2) for p in mt['precision']] + ['']])
    body += (f'<p>Balanced accuracy {fmt(mt["balanced_accuracy"])}; AUC protein vs junk {fmt(mt["auc_protein_vs_junk"])}; '
             f'AUC secondary structure vs likely protein {fmt(mt["auc_ss_vs_likely"])}.</p>'
             + (f'<p>{html.escape(snr_line)}</p>' if snr_line else ''))
    body += '<h2>Per fold</h2>' + table(['fold', 'entries', 'classes', 'balanced accuracy', 'AUC protein', 'AUC ss'], folds_rows)
    body += '<h2>Per entry</h2>' + table(['entry', 'classes', 'balanced accuracy', 'AUC protein', 'AUC ss'], entry_rows)
    body += '<h2>By kind of class</h2>' + table(['class kind', 'classes', '% junk', '% ss', '% likely'], strata_rows)
    if so:
        body += f'<h2>Same object</h2><p>{html.escape(SAME_NOTE)}</p>' + ''.join(table(h, r) for h, r in same_object_tables(so))
    body += ('<h2>Errors</h2><p>Per label and wrong prediction, the classes predicted most confidently. Caption: run, class; '
             'the wrong group\'s probability; helix visibility (12-6 A) or the junk kind; particles (junk).</p>')
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            sel = np.where((lab == i) & (pred == j))[0]
            if not len(sel):
                continue
            sel = sel[np.argsort(-P[sel, j])][:ngal]
            tiles = []
            for k in sel:
                m = meta[k]
                extra = f'vis {float(m["cnr_helix_12_6"]):.2f}' if i > 0 else (m['junk_kind'] or '')
                cap = f'{html.escape(m["run"])} c{m["cls"]}<br>p {P[k, j]:.2f} · {html.escape(extra)}<br>{m["pop"]} ({m["njunk"]})'
                tip = (f'{m["run"]} class {m["cls"]}: label {GROUPS[i]}, predicted {GROUPS[j]}; P = '
                       + ', '.join(f'{GROUPS[g]} {P[k, g]:.2f}' for g in range(3))
                       + f'; snr {m["snr"]}; res_A {m["res_A"]}; helix vis {m["cnr_helix_12_6"]}, strand vis {m["cnr_strand_12_6"]}')
                tiles.append(tile(np.asarray(X[k, 0], np.float64), cap, tip))
            body += f'<h2>{GROUPS[i]} predicted {GROUPS[j]} ({int(((lab == i) & (pred == j)).sum())})</h2><div class="g">{"".join(tiles)}</div>'
    open(path, 'w').write(page(title, body))


def read_class_doc(path, n):
    """Population and resolution per class from a SIMPLE class document (class=, pop=, res= per line, e.g.
    classdoc_ranked.txt or a printed cls2D field); a line without class= is the next class."""
    pop, res = np.full(n, np.nan), np.full(n, np.nan)
    for i, line in enumerate(open(path)):
        v = dict(re.findall(r'(\w+)=(\S+)', line))
        if 'pop' not in v and 'res' not in v:
            continue                                         # blank or other lines
        c = int(float(v['class'])) if 'class' in v else i + 1
        if 1 <= c <= n:
            pop[c - 1] = float(v.get('pop', 'nan'))
            res[c - 1] = float(v.get('res', 'nan'))
    return pop, res


# ------------------------------------------------------------------ subcommands
def plain(v):
    return json.loads(json.dumps(v, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))


def cmd_train(a):
    os.makedirs(a.out, exist_ok=True)
    logf = open(os.path.join(a.out, 'train.log'), 'a')

    def log(s):
        print(s)
        logf.write(s + '\n')
        logf.flush()
        sys.stdout.flush()
    if a.nthr > 0:
        torch.set_num_threads(a.nthr)
    device = pick_device(a.device)
    if a.gpu_augment and device.type != 'cuda':
        raise SystemExit('--gpu-augment requires a CUDA device')
    if a.gpu_cache and not a.gpu_augment:
        raise SystemExit('--gpu-cache requires --gpu-augment')
    if a.gpu_augment and a.aug_noise > 0 and not 0 < a.aug_noise_min <= 1:
        raise SystemExit('--aug-noise-min must be in (0, 1] with --gpu-augment')
    xm, meta, info = load_data(a.data)
    nch = 1 if a.channels == 'avg' else 3
    X = torch.from_numpy(np.array(xm))                     # float16, all 3 channels in memory (augmentation needs the halves)
    noise_cache = None
    if a.gpu_cache:
        start = time.time()
        X, noise_cache = cache_gpu_data(X, device)
        log(f'cached classes and noise statistics on {device} in {time.time() - start:.1f} s')
    lab = np.array([int(m['label']) for m in meta])
    pf = np.array([float(m['protein_frac']) for m in meta], np.float32)
    real = is_real(meta)
    log(f'{time.strftime("%Y-%m-%d %H:%M")} train: {len(meta)} classes ({", ".join(f"{(lab == k).sum()} {g}" for k, g in enumerate(GROUPS))}), '
        f'{len(info["entries"])} entries' + (f', {real.sum()} of the classes real, of {len({m["entry"] for m in meta if m["kind"] == "real"})} datasets' if real.any() else '')
        + f'; device {device}, torch {torch.__version__}; {vars(a)}')
    pm = pair_meta(meta) if a.pair_weight > 0 and a.embed > 0 else None      # --embed 0 is also no head
    if pm is not None and len(PairSampler(pm, lab, np.arange(len(meta)), a).runs) < 2:
        log('WARNING: fewer than two objects with protein classes in two runs: no same-object head')
        pm = None
    cfg = {'width': a.width, 'dropout': a.dropout, 'channels': a.channels, 'gpu_augment': a.gpu_augment,
           'gpu_cache': a.gpu_cache, 'share_eval': a.share_eval, 'aug_noise': a.aug_noise,
           'aug_noise_min': a.aug_noise_min, 'aug_bg': a.aug_bg, 'box': info['box'], 'smpd': info['smpd'],
           'groups': list(GROUPS), 'epochs': a.epochs, 'batch': a.batch, 'lr': a.lr, 'wd': a.wd, 'seed': a.seed,
           'embed': a.embed if pm is not None else 0, 'pair_weight': a.pair_weight if pm is not None else 0.0,
           'pair_objects': a.pair_objects, 'pair_per': a.pair_per, 'min_group': a.min_group,
           'data': os.path.abspath(a.data), 'data_counts': info['counts'], 'entries': info['entries'],
           'label_rule': info['label_rule']}
    summary = {}
    if a.folds:
        key = 'entry' if a.split == 'entry' else 'run'
        groups = sorted({m[key] for m in meta})
        if len(groups) < a.folds:
            raise SystemExit(f'{len(groups)} {key}s for {a.folds} folds: use fewer folds' +
                             (' or --split run to test the mechanics' if key == 'entry' else ''))
        real_groups = sorted({m[key] for m in meta if m['kind'] == 'real'}) if key == 'entry' else []
        sim_groups = [g for g in groups if g not in real_groups]     # their folds are those of a run without real data
        order = np.random.default_rng(a.seed).permutation(len(sim_groups))
        fold_of = {sim_groups[g]: i % a.folds for i, g in enumerate(order)}
        order = np.random.default_rng(a.seed + 1).permutation(len(real_groups))
        fold_of.update({real_groups[g]: i % a.folds for i, g in enumerate(order)})
        fold = np.array([fold_of[m[key]] for m in meta])
        if key == 'run':
            log('WARNING: folds of runs, not entries; the same protein is in training and validation, so these numbers '
                'only test the mechanics')
        P = np.zeros((len(meta), 3))
        curves, folds_rows, fold_metrics, pair_parts, mix_rows = [], [], [], [], []
        mix_rng = np.random.default_rng(a.seed)
        for f in range(a.folds):
            tr, va = np.where(fold != f)[0], np.where(fold == f)[0]
            model, curve, _ = train_model(X, lab, pf, tr, va, a, device, log, f'fold {f + 1}/{a.folds}', pm, noise_cache)
            curves += curve
            keep = (lab[va] > 0) & ~real[va]
            E = None
            if a.share_eval and model.pair is not None and keep.any():
                lg, E = logits_and_embeds_of(model, X, va, keep, device, a.batch * 2, nch)
            else:
                lg = logits_of(model, X, va, device, a.batch * 2, True, nch)
            P[va] = group_probs(lg)
            mt_tr = metrics(group_probs(logits_of(model, X, tr, device, a.batch * 2, False, nch)), lab[tr])
            mt = metrics(P[va], lab[va])
            fold_metrics.append({'fold': f + 1, 'groups': sorted({meta[i][key] for i in va}), 'validation': mt,
                                 'training_balanced_accuracy': mt_tr['balanced_accuracy']})
            folds_rows.append([f + 1, ' '.join(sorted({meta[i][key] for i in va})), len(va), fmt(mt['balanced_accuracy']),
                               fmt(mt['auc_protein_vs_junk']), fmt(mt['auc_ss_vs_likely'])])
            log(f'fold {f + 1}: validation balanced accuracy {fmt(mt["balanced_accuracy"])}, training (no augmentation) '
                f'{fmt(mt_tr["balanced_accuracy"])}')
            if a.keep_folds:
                torch.save({'state': {k: v.cpu() for k, v in model.state_dict().items()}, 'config': plain(dict(cfg, fold=f + 1))},
                           os.path.join(a.out, f'cv_fold{f + 1}.pt'))
            if model.pair is not None and keep.any():
                ix = va[keep]                              # held-out simulated protein classes
                if E is None:
                    E = embeds_of(model, X, ix, device, a.batch * 2, nch)
                L = same_logits(model, E)
                if a.keep_folds:                              # ix: the classes' rows in the data; L their log-odds
                    np.savez_compressed(os.path.join(a.out, f'cv_same_fold{f + 1}.npz'), ix=ix, L=L.astype(np.float32))
                pair_parts.append(pair_sets(L, pm, ix))
                mix_rows += mixtures(L, pm, ix, a.mixtures, mix_rng, a.min_group, f + 1)
                q = pair_metrics(pair_parts[-1])['all']
                fold_metrics[-1]['same_object'] = q
                log(f'fold {f + 1}: same object, {len(ix)} held-out protein classes: AUC against unrelated '
                    f'{fmt(q["auc_same_vs_unrelated"])}, against a part missing {fmt(q["auc_same_vs_part_missing"])}')
        mt = metrics(P, lab)
        entry_rows = []
        for e in sorted({m['entry'] for m in meta}):
            s = np.array([m['entry'] == e for m in meta])
            me = metrics(P[s], lab[s])
            entry_rows.append([e, int(s.sum()), fmt(me['balanced_accuracy']), fmt(me['auc_protein_vs_junk']), fmt(me['auc_ss_vs_likely'])])
        strata = {}
        for k, m in enumerate(meta):
            strata.setdefault(stratum(m), []).append(k)
        pred = P.argmax(1)
        strata_rows = [[s, len(ix)] + [f'{100 * np.mean(pred[ix] == g):.0f}' for g in range(3)] for s, ix in sorted(strata.items())]
        with open(os.path.join(a.out, 'cv_predictions.tsv'), 'w') as f:
            cols = list(meta[0].keys())
            f.write('\t'.join(cols + ['fold', 'p_junk', 'p_ss', 'p_likely', 'predicted']) + '\n')
            for k, m in enumerate(meta):
                f.write('\t'.join([m[c] for c in cols] + [str(fold[k] + 1)] + [f'{v:.4f}' for v in P[k]] + [GROUPS[pred[k]]]) + '\n')
        with open(os.path.join(a.out, 'cv_curves.tsv'), 'w') as f:
            f.write('fold\tepoch\ttrain_loss\tvalidation_loss\n')
            for tag, ep, tl, vl in curves:
                f.write(f'{tag.split()[1].split("/")[0]}\t{ep}\t{tl:.5f}\t{vl:.5f}\n')
        by_snr = ss_auc_by_snr(P, lab, meta)
        snr_line = ('AUC secondary structure vs likely protein within particle-SNR bands (ss / likely classes): '
                    + '; '.join(f'{b}: {fmt(v)} ({ns}/{nl})' for b, ns, nl, v in by_snr)
                    + f'; overall {fmt(mt["auc_ss_vs_likely"])}. If the bands are well below the overall AUC, the network reads '
                    + 'the noise level rather than the secondary structure.')
        so, so_lines = None, []
        if pair_parts:
            so = {'pairs': pair_metrics({k: np.concatenate([q[k] for q in pair_parts]) for k in pair_parts[0]}),
                  'mixtures': mixture_metrics(mix_rows)}
            so_lines = ['', 'Same object:'] + [l for h, r in same_object_tables(so) for l in text_table(h, r) + ['']] + ['  ' + SAME_NOTE]
            with open(os.path.join(a.out, 'cv_mixtures.tsv'), 'w') as f:
                f.write('fold\tkind\tobjects\testimated\tclasses\tadjusted_rand\n')
                for r in mix_rows:
                    f.write('\t'.join(str(v) for v in r[:5]) + f'\t{r[5]:.4f}\n')
        intro = (f'{a.folds}-fold cross-validation by {key}; every class predicted by the model that did not train on it. '
                 f'{len(meta)} classes from {len(info["entries"])} entries; {a.epochs} epochs, width {a.width}, channels '
                 f'{a.channels}. Labels: {info["label_rule"]}.')
        real_lines = []
        if real.any():                       # how the real classes do, and the simulated ones without them
            real_lines = [''] + report_lines(metrics(P[real], lab[real]), 'Real classes, labelled by hand (out of fold: their dataset held out):')
            if (~real).any():
                real_lines += [''] + report_lines(metrics(P[~real], lab[~real]), 'Simulated classes (out of fold):')
        lines = [intro, ''] + report_lines(mt, 'All classes (out of fold):') + ['  ' + snr_line] + real_lines + ['', 'Per fold:'] + \
            ['  ' + '  '.join(str(v) for v in r) for r in folds_rows] + ['', 'Per entry:'] + \
            ['  ' + '  '.join(str(v) for v in r) for r in entry_rows] + ['', 'By kind of class (% predicted junk / ss / likely):'] + \
            [f'  {r[0]:34s} {r[1]:5d}  ' + '  '.join(f'{v:>4s}' for v in r[2:]) for r in strata_rows] + so_lines
        open(os.path.join(a.out, 'cv_report.txt'), 'w').write('\n'.join(lines) + '\n')
        cv_html(os.path.join(a.out, 'cv_report.html'), 'Class-average CNN: cross-validation', intro, mt, folds_rows, entry_rows,
                strata_rows, xm, meta, P, lab, a.gallery, snr_line, so)
        log('\n'.join(lines))
        summary = {'folds': a.folds, 'split': key, 'out_of_fold': mt, 'per_fold': fold_metrics,
                   'ss_auc_by_snr': [{'snr': b, 'n_ss': ns, 'n_likely': nl, 'auc': v} for b, ns, nl, v in by_snr]}
        if so:
            summary['same_object'] = so
        json.dump(summary, open(os.path.join(a.out, 'cv_metrics.json'), 'w'), indent=1)
    if not a.no_final:
        model, _, _ = train_model(X, lab, pf, np.arange(len(meta)), np.array([], int), a, device, log, 'final', pm, noise_cache)
        cfg['cv'] = {k: summary[k] for k in ('folds', 'split', 'out_of_fold', 'same_object') if k in summary} if summary else None
        cfg = plain(cfg)                     # plain Python values only, so that torch.load(weights_only=True) reads it
        torch.save({'state': {k: v.cpu() for k, v in model.state_dict().items()}, 'config': cfg}, os.path.join(a.out, 'model.pt'))
        log(f'final model: {os.path.join(a.out, "model.pt")}')


def cmd_predict(a):
    if a.nthr > 0:
        torch.set_num_threads(a.nthr)
    device = pick_device(a.device)
    ck = torch.load(a.model, map_location='cpu', weights_only=True)
    cfg = ck['config']
    nch = 1 if cfg['channels'] == 'avg' else 3
    model = Net(nch, cfg['width'], cfg['dropout'], cfg.get('embed', 0))
    model.load_state_dict(ck['state'])
    model.to(device)
    avg, smpd, _, _ = T.read_mrc(a.stk)
    smpd = a.smpd or smpd
    stem = a.stk[:-4] if a.stk.endswith('.mrc') else a.stk
    ev = T.read_mrc(a.even or stem + '_even.mrc')[0] if nch == 3 else avg
    od = T.read_mrc(a.odd or stem + '_odd.mrc')[0] if nch == 3 else avg
    xs, empty = [], []
    for i in range(len(avg)):
        ch = [np.asarray(im[i], np.float64) for im in (avg, ev, od)]
        empty.append(bool(ch[0].std() == 0))
        if abs(smpd - cfg['smpd']) > 1e-3 or ch[0].shape[-1] != cfg['box']:
            ch = [resample(im, smpd, cfg['smpd'], cfg['box']) for im in ch]
        xs.append(normalise(*ch)[:nch].astype(np.float32))
    X = torch.from_numpy(np.stack(xs))
    P = group_probs(logits_of(model, X, np.arange(len(xs)), device, 32, True))
    pred = P.argmax(1)
    labels = json.load(open(a.labels)) if a.labels else {}
    pop, res = read_class_doc(a.cls, len(P)) if a.cls else (np.full(len(P), np.nan), np.full(len(P), np.nan))
    nf = lambda v, d=0: '' if not np.isfinite(v) else f'{v:.{d}f}'   # noqa: E731
    emp = np.array(empty)
    # the classes not called junk grouped into objects
    obj, support, nobj = np.zeros(len(P), int), np.full(len(P), np.nan), None
    sel = np.where((pred > 0) & ~emp)[0]
    if model.pair is not None and not 0 < a.same_prior < 1:
        raise SystemExit('--same-prior must be between 0 and 1')
    if model.pair is not None:
        nobj = 0
    if nobj == 0 and len(sel):
        L = same_logits(model, embeds_of(model, X, sel, device, 32)) + math.log(a.same_prior / (1 - a.same_prior))
        obj[sel], nobj = cluster_same(L, a.min_group if a.min_group else cfg.get('min_group', 2))
        support[sel] = object_support(L, obj[sel])
    with open(a.out, 'w') as f:
        f.write('class\tp_junk\tp_ss\tp_likely\tpredicted\tlabel\tpop\tres_A' + ('\tobject\tp_same' if nobj is not None else '') + '\n')
        for i in range(len(P)):
            g = 'empty' if empty[i] else GROUPS[pred[i]]
            f.write(f'{i + 1}\t' + '\t'.join(f'{v:.4f}' for v in P[i]) + f'\t{g}\t{labels.get(str(i + 1), "")}\t{nf(pop[i])}\t{nf(res[i], 1)}'
                    + ((f'\t{obj[i]}\t{nf(support[i], 4)}' if i in sel else '\t\t') if nobj is not None else '') + '\n')
    counts = {GROUPS[g]: int(((pred == g) & ~emp).sum()) for g in range(3)}
    counts['empty'] = int(emp.sum())
    kept = float(np.nansum(pop[(pred > 0) & ~emp])) if a.cls else None
    total = float(np.nansum(pop)) if a.cls else None
    print(f'{len(P)} classes at {smpd:.3f} A (model {cfg["smpd"]} A, box {cfg["box"]}): ' + ', '.join(f'{v} {k}' for k, v in counts.items())
          + (f'; particles in protein classes {kept:.0f} of {total:.0f}' if a.cls else '') + f'; written to {a.out}')
    sizes = [int((obj == g).sum()) for g in range(1, (nobj or 0) + 1)]
    if nobj is not None:
        print(f'objects among the {len(sel)} classes not called junk: {nobj}' + (f' ({", ".join(str(n) for n in sizes)} classes)' if nobj else '')
              + f'; in none: {len(sel) - sum(sizes)}')
    json.dump({'stk': os.path.abspath(a.stk), 'model': os.path.abspath(a.model), 'trained_on': cfg['entries'], 'classes': len(P),
               'counts': counts, 'particles_kept': kept, 'particles_total': total,
               'objects': nobj, 'object_classes': sizes, 'classes_in_no_object': len(sel) - sum(sizes) if nobj is not None else None,
               'html': os.path.abspath(a.html) if a.html else None, 'tsv': os.path.abspath(a.out),
               'date': time.strftime('%Y-%m-%d %H:%M')},
              open(os.path.splitext(a.out)[0] + '.json', 'w'), indent=1)
    body = f'<p>{html.escape(a.stk)}, {len(P)} classes; model {html.escape(a.model)} (trained on {html.escape(", ".join(cfg["entries"]))}).</p>'
    if a.cls:
        body += (f'<p>Particles in the classes called protein (secondary structure or likely protein): {kept:.0f} of {total:.0f} '
                 f'({100 * kept / max(total, 1):.0f}%). Captions: class, probability of its group, particles, resolution.</p>')
    if labels:
        yes = [i for i in range(len(P)) if labels.get(str(i + 1)) == 'yes' and not empty[i]]
        no = [i for i in range(len(P)) if labels.get(str(i + 1)) == 'no' and not empty[i]]
        a_ss = auc(P[yes, 1], P[no, 1])
        rows = [[lab_name, len(ix)] + [int((pred[ix] == g).sum()) for g in range(3)]
                for lab_name, ix in (('labelled yes', yes), ('labelled no', no))]
        print(f'labels: {len(yes)} yes, {len(no)} no; AUC of P(secondary structure), yes against no: {fmt(a_ss)}')
        for r in rows:
            print(f'  {r[0]:13s} {r[1]:4d}: predicted junk {r[2]}, ss {r[3]}, likely {r[4]}')
        body += f'<p>Your labels: AUC of P(secondary structure), yes against no, {fmt(a_ss)}.</p>'
        body += table(['label', 'classes'] + [f'predicted {g}' for g in GROUPS], rows)
    if a.html:
        for g in range(3):
            ix = [i for i in np.argsort(-P[:, g]) if pred[i] == g and not empty[i]]
            tiles = []
            for i in ix:
                lab_txt = labels.get(str(i + 1), '')
                cap = f'c{i + 1} · p {P[i, g]:.2f}' + (f'<br>{nf(pop[i])} ptcls · {nf(res[i], 1)} Å' if np.isfinite(pop[i]) else '') \
                    + (f'<br>label {html.escape(lab_txt)}' if lab_txt else '')
                tip = f'class {i + 1}: ' + ', '.join(f'{GROUPS[k]} {P[i, k]:.2f}' for k in range(3))
                tiles.append(tile(avg[i], cap, tip))
            body += f'<h2>{GROUPS[g]} ({len(ix)})</h2><div class="g">{"".join(tiles)}</div>'
        if nobj is not None:
            body += (f'<h2>Objects: {nobj}</h2><p>The {len(sel)} classes not called junk, grouped by the model\'s same-object '
                     f'output (prior {a.same_prior:g} that two classes are one object). Captions: class, its mean probability of '
                     f'being the same object as the other classes of its object (for a class in none: as those of the nearest '
                     f'object), particles, resolution.</p>')
            for g in list(range(1, nobj + 1)) + [0]:
                ix = sorted(sel[obj[sel] == g], key=lambda i: -np.nan_to_num(support[i], nan=-1.0))
                if not len(ix):
                    continue
                tiles = [tile(avg[i], f'c{i + 1} · p {nf(support[i], 2) or "n/a"}'
                              + (f'<br>{nf(pop[i])} ptcls · {nf(res[i], 1)} Å' if np.isfinite(pop[i]) else ''),
                              f'class {i + 1}: {GROUPS[pred[i]]} {P[i, pred[i]]:.2f}') for i in ix]
                body += (f'<h2>{"Object " + str(g) if g else "In no object"} ({len(ix)} classes'
                         + (f', {np.nansum(pop[ix]):.0f} particles' if a.cls else '') + f')</h2><div class="g">{"".join(tiles)}</div>')
        open(a.html, 'w').write(page('Class-average CNN: predictions', body))
        print(f'page: {a.html}')


def cmd_summary(a):
    """One page over a run: the set, the training data, the model, the cross-validation, the predictions."""
    md = os.path.abspath(a.model_dir)
    out = os.path.abspath(a.out or os.path.join(md, 'summary.html'))
    pred_dir = os.path.abspath(a.pred_dir or os.path.join(md, 'predictions'))
    link = lambda p, t: f'<a href="{html.escape(os.path.relpath(p, os.path.dirname(out)))}">{html.escape(t)}</a>'   # noqa: E731
    body = (f'<p>{time.strftime("%Y-%m-%d %H:%M")}. Model folder {html.escape(md)}'
            + (f'; simulated set {html.escape(os.path.abspath(a.set))}' if a.set else '') + '.</p>')
    # the simulated set
    if a.set and os.path.exists(os.path.join(a.set, 'entries.tsv')):
        last = {}
        for line in open(os.path.join(a.set, 'entries.tsv')):
            f = line.rstrip('\n').split('\t')
            if f and f[0].startswith('EMD-'):
                last[f[0]] = f                                # the latest round's line
        runs = {}
        rdir = os.path.join(a.set, 'runs')
        for d in os.listdir(rdir) if os.path.isdir(rdir) else []:
            m = NAME.match(d)
            if m and os.path.exists(os.path.join(rdir, d, 'run.json')):
                runs.setdefault(m.group('entry'), []).append('map' if not m.group('kind') else m.group('kind') + m.group('cut'))
        st = [f[4].split(':')[0].split(' in ')[0] for f in last.values()]
        body += (f'<h2>Simulated set</h2><p>{len(last)} entries: ' + ', '.join(f'{st.count(x)} {x}' for x in sorted(set(st)))
                 + f'; {sum(len(v) for v in runs.values())} runs.</p>')
        rows = []
        for e, f in last.items():
            k = runs.get(e, [])
            lp = '/'.join(sorted((x[2:] for x in k if x.startswith('lp')), key=int)) or '-'
            pr = '/'.join(sorted((x[2:] for x in k if x.startswith('pr')), key=int)) or '-'
            g = lambda i: f[i] if len(f) > i else ''   # noqa: E731
            rows.append([e, g(3), g(2), g(9), g(5), g(6), k.count('map'), lp, pr, k.count('sub'), g(4)[:70]])
        body += table(['entry', 'protein', 'group', 'res (Å)', 'diameter (Å)', 'map-model cc', 'map runs', 'lp', 'pr',
                       'part-missing runs', 'status'], rows)
    # training data and model
    info_p = os.path.join(md, 'data', 'info.json')
    if os.path.exists(info_p):
        info = json.load(open(info_p))
        body += (f'<h2>Training data</h2><p>{sum(info["counts"].values())} classes from {len(info["entries"])} entries: '
                 + ', '.join(f'{v} {k}' for k, v in info['counts'].items()) + f'. Labels: {html.escape(info["label_rule"])}.</p>')
    mp = os.path.join(md, 'model.pt')
    if os.path.exists(mp):
        cfg = torch.load(mp, map_location='cpu', weights_only=True)['config']
        keys = ('epochs', 'width', 'channels', 'batch', 'lr', 'wd', 'gpu_augment', 'gpu_cache', 'share_eval',
                'aug_noise', 'aug_noise_min', 'aug_bg', 'box', 'smpd',
                'embed', 'pair_weight')
        body += '<h2>Model</h2><p>' + link(mp, 'model.pt') + ': ' + ', '.join(f'{k} {cfg[k]}' for k in keys if k in cfg) + '.</p>'
    # cross-validation
    cvp = os.path.join(md, 'cv_metrics.json')
    if os.path.exists(cvp):
        cv = json.load(open(cvp))
        mt = cv['out_of_fold']
        c = np.array(mt['confusion'])
        body += (f'<h2>Cross-validation</h2><p>{cv["folds"]} folds by {cv["split"]}; every class predicted by the model that did not '
                 f'train on its {cv["split"]}. Balanced accuracy {fmt(mt["balanced_accuracy"])}, accuracy {fmt(mt["accuracy"])}; '
                 f'AUC protein vs junk {fmt(mt["auc_protein_vs_junk"])}; AUC secondary structure vs likely protein '
                 f'{fmt(mt["auc_ss_vs_likely"])}. ' + link(os.path.join(md, 'cv_report.html'), 'Full report with galleries') + '.</p>')
        body += table(['label \\ predicted'] + list(GROUPS) + ['recall'],
                      [[GROUPS[i]] + [int(c[i, j]) for j in range(3)] + [fmt(mt['recall'][i], 2)] for i in range(3)]
                      + [['precision'] + [fmt(p, 2) for p in mt['precision']] + ['']])
        if cv.get('ss_auc_by_snr'):
            body += ('<p>Secondary structure vs likely protein within particle-SNR bands: '
                     + '; '.join(f'{b["snr"]}: {fmt(b["auc"])} ({b["n_ss"]}/{b["n_likely"]})' for b in cv['ss_auc_by_snr'])
                     + '. Bands well below the overall AUC would mean the network reads the noise level.</p>')
        body += table(['fold', 'held-out', 'classes', 'balanced accuracy', 'on its training classes', 'AUC protein', 'AUC ss'],
                      [[f['fold'], ' '.join(f['groups']), f['validation']['n'], fmt(f['validation']['balanced_accuracy']),
                        fmt(f['training_balanced_accuracy']), fmt(f['validation']['auc_protein_vs_junk']),
                        fmt(f['validation']['auc_ss_vs_likely'])] for f in cv['per_fold']])
        if cv.get('same_object'):
            body += f'<h3>Same object</h3><p>{html.escape(SAME_NOTE)}</p>' + ''.join(table(h, r) for h, r in same_object_tables(cv['same_object']))
    # predictions
    recs = []
    if os.path.isdir(pred_dir):
        for f in sorted(os.listdir(pred_dir)):
            if f.endswith('.json'):
                r = json.load(open(os.path.join(pred_dir, f)))
                if 'counts' in r:
                    recs.append(r)
    if recs:
        rows = []
        for r in recs:
            k = r['counts']
            kept = (f'{r["particles_kept"]:.0f} of {r["particles_total"]:.0f}' if r.get('particles_total') else '')
            name = os.path.splitext(os.path.basename(r['tsv']))[0]
            rows.append([(link(r['html'], name) if r.get('html') else html.escape(name))
                         + f'<br><span class="cap">{html.escape(r["stk"])}</span>', r['classes'], k.get('junk', 0), k.get('secondary_structure', 0),
                         k.get('likely_protein', 0), k.get('empty', 0), kept, '' if r.get('objects') is None else r['objects'],
                         html.escape(os.path.basename(r['model']))])
        body += '<h2>Predictions</h2>' + ('<table><tr>' + ''.join(f'<th>{h}</th>' for h in (
            'class averages', 'classes', 'junk', 'secondary structure', 'likely protein', 'empty', 'particles in protein classes',
            'objects', 'model')) + '</tr>' + ''.join('<tr>' + ''.join(f'<td>{v}</td>' for v in r) + '</tr>' for r in rows) + '</table>')
    open(out, 'w').write(page('Class-average CNN: summary', body))
    print(f'summary: {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    t = sub.add_parser('train')
    t.add_argument('--data', required=True)
    t.add_argument('--out', required=True)
    t.add_argument('--folds', type=int, default=5, help='cross-validation folds of whole entries; 0: final model only {5}')
    t.add_argument('--split', choices=('entry', 'run'), default='entry')
    t.add_argument('--no-final', action='store_true', help='cross-validation only')
    t.add_argument('--keep-folds', action='store_true',
                   help='keep every fold\'s model (cv_fold<k>.pt) and its held-out same-object log-odds (cv_same_fold<k>.npz)')
    t.add_argument('--epochs', type=int, default=40)
    t.add_argument('--batch', type=int, default=32)
    t.add_argument('--lr', type=float, default=1e-3)
    t.add_argument('--wd', type=float, default=0.05, help='AdamW weight decay {0.05}')
    t.add_argument('--width', type=int, default=32, help='channels of the first layer {32}')
    t.add_argument('--dropout', type=float, default=0.3)
    t.add_argument('--channels', choices=('avg+halves', 'avg'), default='avg+halves')
    t.add_argument('--eval-every', type=int, default=1, help='validation loss every N epochs {1}')
    t.add_argument('--gallery', type=int, default=16, help='error tiles per confusion cell in the report {16}')
    t.add_argument('--aug-noise', type=float, default=0.5, help='share of classes given fewer particles\' noise {0.5}')
    t.add_argument('--aug-noise-min', type=float, default=0.05, help='least particle fraction of that augmentation {0.05}')
    t.add_argument('--aug-bg', type=float, default=0.5, help='share of classes given noise outside their mask {0.5}')
    t.add_argument('--gpu-augment', action='store_true', help='prepare and augment training batches on CUDA')
    t.add_argument('--gpu-cache', action='store_true', help='cache classes and noise statistics on CUDA; requires --gpu-augment')
    t.add_argument('--share-eval', action='store_true',
                   help='reuse cross-validation feature passes for pair embeddings; results may vary slightly with batch size')
    t.add_argument('--pair-weight', type=float, default=1.0,
                   help='weight of the same-object loss; 0: no same-object head, the model and training of before it {1}')
    t.add_argument('--embed', type=int, default=64, help='numbers of the same-object embedding {64}')
    t.add_argument('--pair-objects', type=int, default=8, help='objects of a pair batch {8}')
    t.add_argument('--pair-per', type=int, default=4, help='classes of each object in a pair batch {4}')
    t.add_argument('--mixtures', type=int, default=200, help='made-up selections of held-out objects per fold {200}')
    t.add_argument('--min-group', type=int, default=2, help='classes a group needs to count as an object {2}')
    t.add_argument('--seed', type=int, default=1)
    t.add_argument('--device', default='auto', help='auto, cpu, cuda, cuda:1, mps {auto}')
    t.add_argument('--nthr', type=int, default=0, help='CPU threads (0: PyTorch default)')
    p = sub.add_parser('predict')
    p.add_argument('--model', required=True)
    p.add_argument('--stk', required=True, help='class averages (MRC); halves from <stk>_even.mrc, <stk>_odd.mrc')
    p.add_argument('--even')
    p.add_argument('--odd')
    p.add_argument('--smpd', type=float, default=0.0, help='pixel size (A) {from the MRC header}')
    p.add_argument('--labels', help="ss_trainer.py's labels.json")
    p.add_argument('--cls', help="SIMPLE's class document (e.g. classdoc_ranked.txt): populations and resolutions")
    p.add_argument('--out', required=True)
    p.add_argument('--html')
    p.add_argument('--same-prior', type=float, default=0.5,
                   help='prior probability that two classes not called junk are one object; above 0.5 gives fewer objects {0.5}')
    p.add_argument('--min-group', type=int, default=0, help='classes a group needs to count as an object {the model\'s, 2}')
    p.add_argument('--device', default='auto')
    p.add_argument('--nthr', type=int, default=0)
    m = sub.add_parser('summary')
    m.add_argument('--model-dir', required=True)
    m.add_argument('--set', help='the simulated set the model was trained on')
    m.add_argument('--pred-dir', help='folder of predict outputs {MODEL_DIR/predictions}')
    m.add_argument('--out', help='{MODEL_DIR/summary.html}')
    a = ap.parse_args()
    {'train': cmd_train, 'predict': cmd_predict, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    main()
