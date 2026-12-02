"""Checks of fit/decel_shape.py on a deceleration of known shape.
Run from the repo root: python tests/test_decel_shape.py, or pytest tests."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     # folder holding fetosim/; no install needed

from fetosim.fit import decel_shape as DS  # noqa: E402

FS = DS.FS
PEAKS = np.array([300.0, 600.0])


def _trace(depth=30.0, fall=10.0, rise=20.0, low=310.0):
    """15 min of dev = baseline - FHR at 4 Hz: one triangular deceleration with its lowest point at `low` s, after the
    first contraction; nothing after the second."""
    t = np.arange(900 * FS) / FS
    dev = np.maximum(0.0, depth * np.minimum((t - (low - fall)) / fall, (low + rise - t) / rise))
    return t, dev


def test_read_gives_the_shape_that_was_drawn():
    t, dev = _trace()
    r = DS.read(t, dev, PEAKS)
    a = r.iloc[0]
    assert abs(a.depth - 30.0) < 1e-9 and abs(a.delay - 10.0) < 1e-9
    assert abs(a.fall - 10.0 * 25 / 30) < 0.3             # from 5 bpm below the baseline to the lowest point
    assert abs(a.rise - 20.0 * 25 / 30) < 0.3
    assert abs(a.length - (a.fall + a.rise + 1 / FS)) < 1e-9
    b = r.iloc[1]                                         # no fall after the second contraction
    assert b.depth == 0.0 and b.length == 0.0 and np.isnan(b.fall) and b.seen == 1.0


def test_an_unreadable_window_has_no_numbers():
    t, dev = _trace()
    ok = np.ones(len(t), bool)
    ok[(t >= 280) & (t < 380)] = False                    # more than half of the first window (270-420 s)
    r = DS.read(t, dev, PEAKS, ok)
    assert np.isnan(r.depth[0]) and r.seen[0] < DS.MIN_SEEN
    assert r.depth[1] == 0.0


def test_measured_reads_a_recording_against_its_baseline():
    t, dev = _trace()
    fhr = 140.0 - dev + np.random.default_rng(0).normal(0, 2.0, len(t))
    fhr[np.random.default_rng(1).random(len(t)) < 0.05] = np.nan         # 5% of the samples missing
    a = DS.measured(fhr, 140.0, PEAKS).iloc[0]
    assert abs(a.depth - 30.0) < 3 and abs(a.delay - 10.0) < 3
    assert abs(a.length - 25.0) < 6


def test_as_recorded_without_variability_is_the_moving_average():
    t, dev = _trace()
    quiet = np.zeros((3, int(DS.BLOCK_S * FS)))
    r = DS.as_recorded(t, 140.0 - dev, 140.0, PEAKS, quiet, np.random.default_rng(0), draws=2)
    want = DS.read(t[:-1], DS.smooth(dev[:-1]), PEAKS)
    assert np.allclose(r.to_numpy(), want.to_numpy(), equal_nan=True)
    assert r.depth[0] < 30.0                              # the moving average takes the tip off


def test_as_recorded_repeats_for_a_seed():
    t, dev = _trace(depth=30.0, fall=30.0, rise=40.0)
    blocks = np.random.default_rng(2).normal(0, 3.0, (40, int(DS.BLOCK_S * FS)))
    blocks -= blocks.mean(axis=1, keepdims=True)
    one = DS.as_recorded(t, 140.0 - dev, 140.0, PEAKS, blocks, np.random.default_rng(3), draws=8)
    same = DS.as_recorded(t, 140.0 - dev, 140.0, PEAKS, blocks, np.random.default_rng(3), draws=8)
    other = DS.as_recorded(t, 140.0 - dev, 140.0, PEAKS, blocks, np.random.default_rng(4), draws=8)
    assert np.allclose(one.to_numpy(), same.to_numpy(), equal_nan=True)
    assert not np.allclose(one.to_numpy(), other.to_numpy(), equal_nan=True)
    assert abs(one.depth[0] - 30.0) < 3 and abs(one.delay[0] - 10.0) < 6        # still the deceleration that was drawn
    assert one.depth[1] < 10                              # variability alone stays under what fit_cord counts as a fall


def test_calm_blocks_keep_clear_of_a_deceleration():
    t, dev = _trace(depth=40.0)
    rng = np.random.default_rng(4)
    fhr = 140.0 - dev + rng.normal(0, 1.5, len(t))
    blocks = DS.calm_blocks(fhr, 140.0)
    assert blocks.shape[1] == int(DS.BLOCK_S * FS) and len(blocks) >= 10
    assert np.abs(blocks.mean(axis=1)).max() < 1e-9 and np.abs(blocks).max() < 10       # no part of the deceleration
    x = DS.variability(blocks, 1000, rng)
    assert len(x) == 1000 and abs(x.mean()) < 1e-9
    assert len(DS.calm_blocks(np.full(100, np.nan), 140.0)) == 0


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('ok', name)
