"""Checks of fit/reflex_check.py on the published parameter set: the numbers it gave when it was written, so that a
change of the model or of the check shows up. Run from the repo root: python tests/test_reflex_check.py, or pytest tests."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     # folder holding fetosim/; no install needed

from fetosim.fit import reflex_check as RC  # noqa: E402


def test_standard_test_published():
    r = RC.standard()
    assert abs(r['depths'][0] - RC.STD_DEPTH) < 0.1      # the cord weight is set for a first deceleration of 25 bpm
    assert abs(r['weight'] - 0.71) < 0.02
    assert abs(r['length'] - 73) < 2 and abs(r['fall'] - 22) < 2 and abs(r['recovery'] - 51) < 2
    assert abs(r['memory'] - 19) < 1.5                   # the fourth deceleration is deeper than the first


def test_occlusion_published():
    o = RC.occlusion()
    assert abs(o['nadir_pct'] - 41.7) < 1 and abs(o['drop4'] - 1.4) < 0.5
    assert abs(o['onset_t63'] - 29.5) < 1.5 and abs(o['recovery_t63'] - 45.3) < 1.5
    assert abs(o['interval'] - 0.9) < 0.5 and abs(o['po2_cycle'] + 1.7) < 0.2 and abs(o['gain'] - 2.9) < 0.2
    assert sorted(RC.passed(o)) == ['gain', 'interval']


def test_other_values_are_used():
    weak = RC.standard(dict(G_KTV=RC.S.params()[RC.S.IDX['G_KTV']] / 2))     # half the vagal gain
    assert weak['weight'] > RC.standard()['weight']      # the same 25 bpm then needs more cord compression


def test_report_lists_every_target():
    text = RC.report()
    assert all(k in text for k in RC.TARGETS)


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
