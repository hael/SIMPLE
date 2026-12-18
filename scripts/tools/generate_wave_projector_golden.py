#!/usr/bin/env python3
"""Regenerate the wave projector reference images with a local SPECTER checkout.

Run in SPECTER's Python environment with that checkout on PYTHONPATH. The
fixture supplies the blob centres and the particle geometry for each case.
Pass an output path to review the reference before replacing the fixture.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import torch
from scipy.spatial.transform import Rotation
from specter import CTF, Exposure, Poses, Specimen
from specter.settings import Propagation


FIXTURE = (Path(__file__).resolve().parents[2]
           / "src/main/commanders/test/simple_test_wave_projector_golden_fixture.f90")
CASES = (
    ("G16_PROJECTION", 16, 300.0, "projection", "negative"),
    ("G16_FB_NEG", 16, 300.0, "firstborn", "negative"),
    ("G16_FB_POS", 16, 300.0, "firstborn", "positive"),
    ("G16_RY_NEG", 16, 300.0, "rytov", "negative"),
    ("G16_RY_POS", 16, 300.0, "rytov", "positive"),
    ("G24_PROJECTION", 24, 100.0, "projection", "negative"),
    ("G24_RY_NEG", 24, 100.0, "rytov", "negative"),
    ("G24_FB_POS", 24, 100.0, "firstborn", "positive"),
)


def read_values(source, name):
    pattern = r"\b" + name + r"\([^)]*\) = reshape\(\[(.*?)\],\s*\["
    match = re.search(pattern, source, re.DOTALL)
    if match is None:
        raise ValueError("Missing reference array " + name)
    return np.array([float(value) for value in re.findall(r"[+-]?\d\.\d+e[+-]\d+", match[1])])


def phantom(box, centres):
    coordinates = np.arange(box) - box // 2
    z, y, x = np.meshgrid(coordinates, coordinates, coordinates, indexing="ij")
    volume = sum(3 * np.exp(-((x - a)**2 + (y - b)**2 + (z - c)**2) / 2) for a, b, c in centres)
    freq = np.fft.fftfreq(box) * box
    kz, ky, kx = np.meshgrid(freq, freq, freq, indexing="ij")
    radius = np.sqrt(kx*kx + ky*ky + kz*kz) / (box // 2)
    taper = 0.5 + 0.5 * np.cos(np.pi * np.clip((radius - 0.70) / 0.15, 0, 1))
    return torch.as_tensor(np.fft.ifftn(np.fft.fftn(volume) * taper).real.copy())


def reference_images(volume, parameters, voltage, model, sign):
    eulers = Rotation.from_euler("ZYZ", parameters[:, :3], degrees=True)
    poses = Poses(torch.as_tensor(eulers.as_quat()), torch.as_tensor(parameters[:, 3:5]),
                  torch.arange(len(parameters)))
    ctf = CTF({
        "dfu": torch.as_tensor(parameters[:, 5] * 1e4),
        "dfv": torch.as_tensor(parameters[:, 6] * 1e4),
        "dfang": torch.as_tensor(parameters[:, 7]),
        "cs": torch.as_tensor(parameters[:, 8] * 1e7),
        "phaseshift": torch.as_tensor(parameters[:, 9]),
    })
    propagation = Propagation(scattering_model=model, ews_curvature_sign=sign,
                              alpha=0.07, oversample=2, pad_fft=False)
    wave = Specimen(volume, 1.0).scatter(poses, voltage=voltage, propagation=propagation)
    images = wave.apply_ctf(ctf).intensity(cc=None).detect(Exposure(1.0), noise=None).array
    box = volume.shape[-1]
    freq = np.fft.fftfreq(box) * box
    kx, ky = np.meshgrid(freq, freq)
    radius2 = kx*kx + ky*ky
    interior = (radius2 > 0) & (radius2 < (box // 2 - 2)**2)
    return np.fft.ifft2(np.fft.fft2(images.detach().cpu().numpy() - 1) * interior).real


def update_images(source, name, images):
    values = ["{: .8e}".format(value) for value in images.ravel()]
    rows = [", ".join(values[i:i+6]) for i in range(0, len(values), 6)]
    pattern = re.compile(r"(\b" + name + r"\(\d+,\d+,2\) = reshape\(\[ &\n    &)(.*?)(\], \[\d+,\d+,2\]\))",
                         re.DOTALL)
    result, replacements = pattern.subn(lambda match: match[1] + ", &\n    &".join(rows) + match[3], source)
    if replacements != 1:
        raise ValueError("Expected one image array " + name)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = FIXTURE.read_text()
    torch.set_num_threads(2)
    for name, box, voltage, model, sign in CASES:
        start = phantom(box, read_values(source, "CENTRES{}".format(box)).reshape(5, 3))
        parameters = read_values(source, name + "_PAR").reshape(2, 10)
        images = reference_images(start, parameters, voltage, model, sign)
        source = update_images(source, name + "_IMG", images)
    args.output.write_text(source)


if __name__ == "__main__":
    main()
