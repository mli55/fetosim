"""Checks of the cord-compression fit per contraction (fit/fit_cord.py) on a synthetic recording made by the model
itself. Run from the repo root: python tests/test_fit_cord.py, or pytest tests."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     # folder holding fetosim/; no install needed

from fetosim.fit import fit_cord as FC  # noqa: E402
from fetosim.fit.fit_window import simulate  # noqa: E402
from fetosim.input.toco_to_pressure import pulses, time_grid  # noqa: E402
from fetosim.model import simulate as S  # noqa: E402

PEAKS = np.array([100.0, 260.0, 430.0, 590.0, 760.0, 930.0, 1090.0, 1300.0, 1480.0, 1650.0])     # s
WEIGHTS = np.array([0.0, 0.6, 0.0, 1.0, 0.45, 0.0, 0.8, 0.5, 0.0, 0.9])     # the cord weight of each contraction
A, REST, NB, FIT = 0.8, 142.0, 900, 600                 # strength, baseline (bpm), bins in all, bins fitted (20 min)


def _recording():
    """30 min of model FHR with the weights above on a 142 bpm baseline, plus noise of sd 1.5 bpm; first 20 min fitted."""
    y = REST + FC.deviation(PEAKS, A, WEIGHTS, NB) + np.random.default_rng(1).normal(0, 1.5, NB)
    rows = np.zeros(NB, bool); rows[:FIT] = True
    return y, rows


def test_weight_one_is_the_published_model():
    pk = np.array([120.0, 330.0, 540.0]); nb = 400
    f = simulate(pulses(pk, time_grid(nb), S.P_CON), 1.0, 1.0, nb)
    assert np.max(np.abs(FC.deviation(pk, 1.0, np.ones(3), nb) - (f - f[0]))) < 0.2     # bells 210 s apart barely overlap


def test_fall_grows_with_the_weight():
    pk = 120.0 + 180.0 * np.arange(6)                    # the fifth of six contractions 3 min apart is read
    d = [float(FC.falls(-FC.deviation(pk, 1.0, np.full(6, c), 600), pk)[4]) for c in (0.0, 0.5, 1.0, 3.0)]
    assert d == sorted(d)
    assert 10 < d[0] < 16 and 58 < d[2] < 66             # through the placenta alone about 13 bpm; published about 62


def test_windows_stop_before_the_next_contraction():
    assert FC.windows([100.0, 160.0, 400.0]) == [(70.0, 145.0), (130.0, 280.0), (370.0, 520.0)]


def test_fit_reproduces_the_falls():
    y, rows = _recording()
    r = FC.fit(y, rows, PEAKS, baseline=REST)
    fitted = np.isfinite(r['c'])
    assert fitted.tolist() == [True] * 7 + [False] * 3           # only the contractions of the fit rows get a weight
    assert np.all(r['c'][:7][WEIGHTS[:7] == 0] == 0)              # no deceleration, no compression
    deep = fitted & (r['target'] >= FC.MIN_FALL)
    assert deep.sum() == 4
    assert np.max(np.abs(r['depth'][deep] - r['target'][deep])) < 1.0        # the model falls as far as the recording
    # a and the weights trade off (the cord sees their product), so the cord pressure is what the fit recovers
    assert np.max(np.abs(r['a'] * r['c'][deep] - A * WEIGHTS[deep])) < 0.12
    assert r['rest'] == REST and r['nb'] == FIT and not r['capped'].any()


def test_missing_stretch_is_not_fitted():
    y, rows = _recording()
    y[200:300] = np.nan                                  # 400-600 s lost: the contraction at 430 s cannot be read
    r = FC.fit(y, rows, PEAKS, baseline=REST)
    assert np.isnan(r['c'][2]) and np.isnan(r['target'][2])
    assert np.isfinite(r['c'][[0, 1, 4, 5, 6]]).all()


def test_default_baseline_runs():
    y, rows = _recording()
    r = FC.fit(y, rows, PEAKS)                           # rolling median: reads low where decelerations are frequent
    assert np.isfinite(r['c'][:7]).all() and r['rest'] < REST + 1


def test_draw_keeps_fitted_weights():
    c = np.array([0.0, 0.5, np.nan, 0.9, np.nan])
    d = FC.draw(c, np.random.default_rng(0), k=4)
    assert d.shape == (4, 5) and np.all(d[:, [0, 1, 3]] == c[[0, 1, 3]])
    assert np.isin(d[:, [2, 4]], [0.0, 0.5, 0.9]).all()
    assert np.array_equal(d, FC.draw(c, np.random.default_rng(0), k=4))          # same generator, same draw
    assert np.all(FC.draw(np.full(3, np.nan), np.random.default_rng(0)) == 0)   # nothing fitted: no compression


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
