"""Reproduce the two-position baseline with no patient files or optimization."""
import json
from pathlib import Path

import numpy as np

from . import posture


def parameters(variant="base"):
    preset = json.loads(Path(__file__).with_name("parameters.json").read_text())[variant]
    design = {"g_vl": preset.pop("g_vl")}
    return posture.build(design=design, S_WUM=1., S_GAIN=1., **preset)


PEAKS = (136, 366, 676, 996)


def pressure():
    grid = np.arange(2401) * 0.5
    values = np.full_like(grid, 15.)
    for peak in PEAKS:
        values += 70 * np.exp(-0.5 * ((grid - peak) / 15.) ** 2)
    return values


def traces(variant="base"):
    p = parameters(variant)
    initial = posture.steady_state(p)
    for pos in (0., 1.):
        _, state, ok = posture.run(p, initial, 1800, post=posture.ramp(1800, 10, 10, pos))
        if not ok:
            raise RuntimeError("Posture settling failed")
        data, _, ok = posture.run(p, state, 1200, post=pos, put=pressure(), out_every=5)
        if not ok:
            raise RuntimeError("Pressure replay failed")
        yield data


def at_peak(trace):
    """Mean peak minus mean of [-60, -40) seconds at 10 Hz."""
    samples = np.asarray(PEAKS) * 10
    pre = samples[:, None] + np.arange(-600, -400)
    return float(np.mean(trace[samples] - trace[pre].mean(axis=1)))
