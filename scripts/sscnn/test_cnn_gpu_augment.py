#!/usr/bin/env python3
import json
import os
import subprocess
import sys
import tempfile
import types
import unittest

import numpy as np
import torch

import cnn_ss


class BatchedAugmentationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(2)

    def devices(self):
        return ['cpu'] + (['cuda'] if torch.cuda.is_available() else [])

    def test_geometric_transforms_match_individual_operations(self):
        a = types.SimpleNamespace(aug_noise=0, aug_noise_min=0.05, aug_bg=0)
        for device in self.devices():
            with self.subTest(device=device):
                x = torch.arange(5 * 3 * 16 * 16, device=device, dtype=torch.float32).reshape(5, 3, 16, 16)
                gen = torch.Generator(device=device).manual_seed(7)
                out = cnn_ss.augment_gpu(x, gen, a)
                gen = torch.Generator(device=device).manual_seed(7)
                k = torch.randint(4, (5,), device=device, generator=gen).tolist()
                flip = (torch.rand(5, device=device, generator=gen) < 0.5).tolist()
                swap = (torch.rand(5, device=device, generator=gen) < 0.5).tolist()
                shifts = torch.randint(-cnn_ss.SHIFT, cnn_ss.SHIFT + 1, (5, 2), device=device, generator=gen).tolist()
                expected = []
                for v, rot, mirror, exchange, shift in zip(x, k, flip, swap, shifts):
                    v = torch.rot90(v, rot, (1, 2))
                    if mirror:
                        v = torch.flip(v, (2,))
                    if exchange:
                        v = v[[0, 2, 1]]
                    expected.append(torch.roll(v, shift, (1, 2)))
                torch.testing.assert_close(out, torch.stack(expected), rtol=0, atol=0)

    def test_noise_and_pair_batches_preserve_half_average(self):
        a = types.SimpleNamespace(aug_noise=1, aug_noise_min=0.05, aug_bg=1)
        for device in self.devices():
            for common in (False, True):
                with self.subTest(device=device, common=common):
                    gen = torch.Generator(device=device).manual_seed(11)
                    halves = torch.randn((4, 2, 32, 32), device=device, generator=gen)
                    ri = cnn_ss.rings(32)[0].to(device)
                    halves[0] *= (ri < 10)
                    halves[1] = 0
                    x = torch.cat((halves.mean(1, keepdim=True), halves), 1)
                    out = cnn_ss.augment_gpu(x, torch.Generator(device=device).manual_seed(4), a, common)
                    repeat = cnn_ss.augment_gpu(x, torch.Generator(device=device).manual_seed(4), a, common)
                    self.assertTrue(torch.isfinite(out).all().item())
                    torch.testing.assert_close(out, repeat, rtol=2e-6, atol=2e-6)
                    torch.testing.assert_close(out[:, 0], out[:, 1:].mean(1), atol=2e-6, rtol=2e-6)
                    self.assertEqual(torch.count_nonzero(out[1]).item(), 0)
                    self.assertGreater(torch.count_nonzero(out[0]).item(), torch.count_nonzero(x[0]).item())

    def test_unmasked_pairs_without_augmentation_are_not_normalised(self):
        a = types.SimpleNamespace(aug_noise=0, aug_noise_min=0, aug_bg=0)
        for device in self.devices():
            with self.subTest(device=device):
                avg = torch.arange(32 * 32, device=device, dtype=torch.float32).reshape(1, 32, 32)
                x = torch.stack((avg, avg + 2, avg - 2), 1)
                out = cnn_ss.augment_gpu(x, torch.Generator(device=device).manual_seed(5), a, common=True)
                torch.testing.assert_close(out[:, 0].flatten().sort().values, avg.flatten().sort().values, rtol=0, atol=0)

    def test_cached_noise_statistics_match_uncached_batches(self):
        a = types.SimpleNamespace(aug_noise=0.5, aug_noise_min=0.05, aug_bg=0.5)
        for device in self.devices():
            with self.subTest(device=device):
                x = torch.randn((9, 3, 32, 32), generator=torch.Generator().manual_seed(7)).half()
                x[2] = 0
                cached, stats = cnn_ss.cache_gpu_data(x, torch.device(device), batch=4)
                ix = [7, 2, 5, 7, 0]
                xb = cached[ix].float()
                for common in (False, True):
                    ref = cnn_ss.augment_gpu(xb, torch.Generator(device=device).manual_seed(6), a, common)
                    got = cnn_ss.augment_gpu(xb, torch.Generator(device=device).manual_seed(6), a, common,
                                              tuple(v[ix] for v in stats))
                    torch.testing.assert_close(got, ref, rtol=1e-5, atol=2e-6)

    def test_pair_loss_and_gradients_match_filtered_reference(self):
        for device in self.devices():
            for objects, runs in (([0, 0, 1, 1], [0, 1, 2, 3]), ([0, 0], [1, 1]),
                                  ([0, 0], [1, 2]), ([0, 1], [1, 2])):
                with self.subTest(device=device, objects=objects, runs=runs):
                    logits = torch.randn(len(objects), len(objects), device=device, requires_grad=True)
                    obj, run = torch.tensor(objects, device=device), torch.tensor(runs, device=device)
                    i, j = torch.triu_indices(len(obj), len(obj), 1, device=device)
                    ok = run[i] != run[j]
                    y, l = (obj[i] == obj[j]).float()[ok], logits[i, j][ok]
                    w = torch.where(y > 0, 0.5 / y.sum().clamp(min=1), 0.5 / (1 - y).sum().clamp(min=1))
                    reference = (torch.nn.functional.binary_cross_entropy_with_logits(l, y, reduction='none') * w).sum() / w.sum().clamp(min=1e-12)
                    actual = cnn_ss.pair_loss(logits, obj, run)
                    torch.testing.assert_close(actual, reference)
                    torch.testing.assert_close(torch.autograd.grad(actual, logits, retain_graph=True)[0],
                                               torch.autograd.grad(reference, logits)[0])

    def test_shared_evaluation_matches_separate_passes(self):
        for device in self.devices():
            with self.subTest(device=device):
                torch.manual_seed(17)
                model = cnn_ss.Net(cin=3, width=8, embed=8).to(device)
                X = torch.randn((11, 3, 32, 32), generator=torch.Generator().manual_seed(19)).to(device)
                idx = np.array([9, 2, 8, 1, 5, 4, 3, 6, 0, 10, 7])
                keep = np.array([True, False, True, False, False, True, False, False, False, True, False])
                ref_logits = cnn_ss.logits_of(model, X, idx, torch.device(device), 4, True, 3)
                ref_embeds = cnn_ss.embeds_of(model, X, idx[keep], torch.device(device), 4, 3)
                logits, embeds = cnn_ss.logits_and_embeds_of(model, X, idx, keep, torch.device(device), 4, 3)
                np.testing.assert_allclose(logits, ref_logits, rtol=1e-5, atol=1e-5)
                torch.testing.assert_close(embeds, ref_embeds, rtol=1e-2, atol=2e-3)
                np.testing.assert_allclose(cnn_ss.same_logits(model, embeds), cnn_ss.same_logits(model, ref_embeds),
                                           rtol=1e-2, atol=2e-3)

    def test_train_cli_writes_model(self):
        with tempfile.TemporaryDirectory() as root:
            data = os.path.join(root, 'data')
            os.mkdir(data)
            rng = np.random.default_rng(42)
            halves = rng.normal(size=(6, 2, 32, 32)).astype(np.float16)
            x = np.concatenate((halves.mean(1, keepdims=True), halves), 1)
            np.save(os.path.join(data, 'x.npy'), x)
            with open(os.path.join(data, 'meta.tsv'), 'w') as f:
                f.write('label\tprotein_frac\tkind\tentry\n')
                for i in range(6):
                    f.write(f'{i % 3}\t{int(i % 3 > 0)}\tmap\tentry\n')
            with open(os.path.join(data, 'info.json'), 'w') as f:
                json.dump({'entries': ['entry'], 'box': 32, 'smpd': 2, 'counts': {}, 'label_rule': 'test'}, f)
            for device, cache in [('cpu', False)] + ([('cuda', False), ('cuda', True)] if torch.cuda.is_available() else []):
                with self.subTest(device=device, cache=cache):
                    out = os.path.join(root, device + str(cache))
                    result = subprocess.run(
                        [sys.executable, os.path.join(os.path.dirname(__file__), 'cnn_ss.py'), 'train',
                         '--data', data, '--out', out, '--device', device, '--folds', '0',
                         '--epochs', '1', '--batch', '6', '--width', '8', '--pair-weight', '0', '--nthr', '2']
                        + (['--gpu-augment'] if device == 'cuda' else []) + (['--gpu-cache'] if cache else []),
                        capture_output=True, text=True)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    model = os.path.join(out, 'model.pt')
                    self.assertTrue(os.path.isfile(model))
                    self.assertEqual(torch.load(model, map_location='cpu', weights_only=True)['config']['gpu_augment'],
                                     device == 'cuda')
                    self.assertEqual(torch.load(model, map_location='cpu', weights_only=True)['config']['gpu_cache'], cache)

    def test_gpu_augmentation_rejects_cpu_device(self):
        with tempfile.TemporaryDirectory() as root:
            result = subprocess.run(
                [sys.executable, os.path.join(os.path.dirname(__file__), 'cnn_ss.py'), 'train',
                 '--data', root, '--out', os.path.join(root, 'out'), '--device', 'cpu', '--gpu-augment'],
                capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('--gpu-augment requires a CUDA device', result.stderr)
            result = subprocess.run(
                [sys.executable, os.path.join(os.path.dirname(__file__), 'cnn_ss.py'), 'train',
                 '--data', root, '--out', os.path.join(root, 'out'), '--device', 'cpu', '--gpu-cache'],
                capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('--gpu-cache requires --gpu-augment', result.stderr)

    def test_cross_validation_with_shared_evaluation(self):
        with tempfile.TemporaryDirectory() as root:
            data = os.path.join(root, 'data')
            os.mkdir(data)
            rng = np.random.default_rng(42)
            np.save(os.path.join(data, 'x.npy'), rng.normal(size=(24, 3, 32, 32)).astype(np.float16))
            with open(os.path.join(data, 'meta.tsv'), 'w') as f:
                f.write('run\tentry\tobject\tkind\tcutoff\tlabel\tprotein_frac\tjunk_kind\tsnr\tdiam_A\n')
                for entry in range(4):
                    for run in range(2):
                        for label in range(3):
                            f.write(f'e{entry}r{run}\te{entry}\te{entry}\tmap\t\t{label}\t'
                                    f'{int(label > 0)}\t\t0.01\t100\n')
            with open(os.path.join(data, 'info.json'), 'w') as f:
                json.dump({'entries': ['e0', 'e1', 'e2', 'e3'], 'box': 32, 'smpd': 2,
                           'counts': {}, 'label_rule': 'test'}, f)
            cases = [('cpu', False), ('cpu', True)] + ([('cuda', True)] if torch.cuda.is_available() else [])
            for device, shared in cases:
                with self.subTest(device=device, shared=shared):
                    out = os.path.join(root, device + str(shared))
                    result = subprocess.run(
                        [sys.executable, os.path.join(os.path.dirname(__file__), 'cnn_ss.py'), 'train',
                         '--data', data, '--out', out, '--device', device, '--folds', '2', '--no-final',
                         '--epochs', '1', '--batch', '6', '--width', '8', '--pair-objects', '2',
                         '--pair-per', '2', '--mixtures', '0', '--gallery', '0', '--keep-folds', '--nthr', '2']
                        + (['--share-eval'] if shared else []) + (['--gpu-augment', '--gpu-cache'] if device == 'cuda' else []),
                        capture_output=True, text=True)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertTrue(os.path.isfile(os.path.join(out, 'cv_same_fold1.npz')))
                    self.assertTrue(os.path.isfile(os.path.join(out, 'cv_report.html')))


if __name__ == '__main__':
    unittest.main()
