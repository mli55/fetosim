"""Checks of input/toco_readable.py on a synthetic TOCO: contractions, a lost stretch, a flat stretch and a short gap.
Run from the repo root: python tests/test_toco_readable.py, or pytest tests."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     # folder holding fetosim/; no install needed

from fetosim.input import toco_readable as TR  # noqa: E402

FS = TR.FS
MIN = 60 * FS


def _toco():
    """50 min at 4 Hz: contractions every 3 min on a tone of 10; minutes 15-25 the TOCO reads 0 (belt off);
    minutes 30-40 it sits at 12 with no movement (belt slipped); 10 s of zeros at minute 45 (a dropout)."""
    t = np.arange(50 * MIN) / FS
    x = 10.0 + sum(40.0 * np.exp(-0.5 * ((t - p) / 15.0) ** 2) for p in np.arange(90.0, t[-1], 180.0))
    x[15 * MIN:25 * MIN] = 0.0
    x[30 * MIN:40 * MIN] = 12.0
    x[45 * MIN:45 * MIN + 10 * FS] = 0.0
    return x


def test_lost_and_flat_stretches_are_unreadable():
    keep = TR.readable(_toco())
    assert keep[:14 * MIN].all()                          # contractions: readable
    assert not keep[15 * MIN:25 * MIN].any()              # zeros for 10 min: lost
    assert not keep[32 * MIN:38 * MIN].any()              # a flat line: no contraction could show
    assert keep[41 * MIN:].all()                          # readable again, the 10-s dropout included


def test_a_short_gap_is_not_lost_a_long_one_is():
    x = _toco()
    assert not TR.lost(x)[45 * MIN:45 * MIN + 10 * FS].any()
    assert TR.lost(x)[15 * MIN:25 * MIN].all()
    x[45 * MIN:46 * MIN] = np.nan                         # a minute missing
    assert TR.lost(x)[45 * MIN:46 * MIN].all()


def test_a_given_lost_mask_replaces_the_rule():
    x = _toco()
    flag = np.zeros(len(x), bool); flag[2 * MIN:4 * MIN] = True        # e.g. the pipeline's qmask_uc > 2
    keep = TR.readable(x, flag)
    assert not keep[2 * MIN:4 * MIN].any()
    assert not keep[17 * MIN:23 * MIN].any()              # the zeros are still unreadable: there the line is flat


def test_fair_blanks_both_traces_on_the_same_samples():
    x = _toco()
    keep = TR.readable(x)
    measured, model = TR.fair(keep, np.full(len(x), 140.0), np.full(len(x) + 8, 135.0))
    assert len(measured) == len(model) == len(x)
    assert np.array_equal(np.isnan(measured), ~keep) and np.array_equal(np.isnan(model), ~keep)
    assert np.nanmax(measured) == 140.0 and np.nanmax(model) == 135.0


def test_shares_add_up():
    s = TR.shares(_toco())
    assert abs(s['lost'] - 10 / 50) < 1e-9                # the 10 minutes of zeros
    assert abs(s['lost'] + s['flat'] - s['unreadable']) < 1e-12
    assert 0.1 < s['flat'] < 0.2                          # the flat stretch, less the edges that still see a contraction
    assert 0.40 < s['last'] < 0.46                        # of minutes 20-50: 5 min of zeros, 8 of the flat line
    assert np.isnan(TR.shares(_toco()[:20 * MIN])['last'])


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('ok', name)
