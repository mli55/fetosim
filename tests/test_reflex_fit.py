"""Checks of fit/reflex_fit.py: the losses of the stored sets when it was written (so that a change of the model or
of the fit shows up), and a recording made by the model itself, on which the values that made it must score best.
Run from the repo root: python tests/test_reflex_fit.py, or pytest tests."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     # folder holding fetosim/; no install needed

from fetosim.fit import decel_shape as DS  # noqa: E402
from fetosim.fit import fit_cord as FC  # noqa: E402
from fetosim.fit import reflex_fit as RF  # noqa: E402
from fetosim.model import simulate as S  # noqa: E402

PEAKS = 150.0 + 150.0 * np.arange(8)                    # s: eight contractions 2.5 min apart
WEIGHTS = np.array([0.0, 1.3, 1.1, 1.6, 0.0, 1.2, 1.5, 1.0])
NB = 700


def _recording(values):
    """What on_recording needs, for a 23-min recording made by the model with `values` and the weights above, with no
    beat-to-beat variability."""
    o = FC.run(PEAKS, values['a'], WEIGHTS, NB, RF.parameters(values), values['sigma'])
    t4 = np.arange(0.0, NB * 2.0, 1.0 / DS.FS)
    rest = float(o['fhr'][0])
    measured = DS.measured(np.interp(t4, o['t'], o['fhr']), rest, PEAKS)
    return dict(peaks_s=PEAKS, nb=NB, measured=measured, blocks=np.zeros((3, int(DS.BLOCK_S * DS.FS))), seed=1)


def test_parameters_are_model_parameters():
    for values in RF.SETS.values():
        assert set(values) == set(RF.SPACE)
        p = RF.parameters(values)
        assert all(k in S.IDX for k in p)
        assert abs(p['G_WCV'] + p['G_WBV'] - 1) < 1e-12 and abs(p['G_WCS'] + p['G_WBS'] - 1) < 1e-12
    assert RF.parameters(RF.PUBLISHED) == {k: float(S.params()[S.IDX[k]]) for k in RF.parameters(RF.PUBLISHED)}
    for name, values in RF.SETS.items():
        assert all(lo <= values[k] <= hi for k, (lo, hi, _) in RF.SPACE.items()) or name == 'published'


def test_identical_published():
    r = RF.on_identical(RF.PUBLISHED)
    assert r['status'] == 'ok' and abs(r['loss'] - 9.0566) < 0.01
    assert abs(r['d35_length'] - 111.5) < 1 and abs(r['d35_fall'] - 28.6) < 1 and abs(r['d35_rise'] - 82.8) < 1
    assert abs(r['no_cord'] - 12.75) < 0.2 and abs(r['deepest'] - 77.8) < 0.5


def test_identical_fitted_sets():
    r = RF.on_identical(RF.SETS['identical'])
    assert abs(r['loss'] - 0.0184) < 0.001
    assert abs(r['d35_length'] - 29.0) < 1 and abs(r['d35_c'] - 1.29) < 0.02
    assert (r['d50_c'] - r['d20_c']) / r['d35_c'] >= 0.5         # the cord weight still grades the depth
    assert RF.on_identical(RF.SETS['recordings'])['loss'] < 1.0         # fitted on recordings, still close on these


def test_candidates_stay_in_the_space_and_repeat():
    c = RF.candidates(16, seed=17)
    assert all(lo <= x[k] <= hi for x in c for k, (lo, hi, _) in RF.SPACE.items())
    assert c == RF.candidates(16, seed=17) and c != RF.candidates(16, seed=18)
    near = RF.candidates(16, seed=1, around=[RF.SETS['identical'], RF.SETS['recordings']])
    ktv = sorted([RF.SETS['identical']['G_KTV'], RF.SETS['recordings']['G_KTV']])
    lo, hi = ktv[0], ktv[1]
    assert all(lo * 0.7 < x['G_KTV'] < hi * 1.4 for x in near)   # the box around the two, a little wider
    assert all(RF.SPACE[k][0] <= x[k] <= RF.SPACE[k][1] for x in near for k in RF.SPACE)


def test_on_recording_prefers_the_values_that_made_it():
    rec = _recording(RF.SETS['identical'])
    own = RF.on_recording(RF.SETS['identical'], **rec)
    pub = RF.on_recording(RF.PUBLISHED, **rec)
    excess = float(np.mean(np.clip(own['c'][own['c'] > 0] - 1.0, 0, None) ** 2))
    assert own['n'] == 6 and own['reproduced'] == 1.0
    assert abs(own['loss'] - excess) < 0.02                      # nothing left but the cost of cord weights above 1
    assert pub['loss'] > own['loss'] + 1.0                       # the published values: the right depth, the wrong shape
    fitted = own['c'][WEIGHTS > 0]
    assert np.max(np.abs(fitted - WEIGHTS[WEIGHTS > 0])) < 0.15  # and the cord weights that were used come back


def test_searches_put_the_lowest_loss_first():
    d = RF.search_identical(n=8, seed=17)
    assert list(d.loss) == sorted(d.loss) and 'spread' in d and len(d) <= 8
    rec = _recording(RF.SETS['identical'])
    s = RF.search_recordings([rec], [RF.PUBLISHED, RF.SETS['identical']], n=2, seed=3, keep=2)
    assert len(s) == 4 and list(s.loss) == sorted(s.loss)
    assert all(abs(s.iloc[0][k] - RF.SETS['identical'][k]) < 1e-12 for k in RF.SPACE)


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('ok', name)
