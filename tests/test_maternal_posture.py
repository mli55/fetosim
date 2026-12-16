"""Regression values for the research solver, independent of the primary simulator."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fetosim.model.posture import baseline


def test_maternal_posture():
    expected = [
        [84.5902, 6.7666, 79.9928, -0.236, -0.173, 3.020, -1.832],
        [69.2682, 5.6564, 81.6600,  0.532, -0.112, 3.742, -2.229],
    ]
    runs = list(baseline.traces())
    assert len(runs) == 2
    for data, reference in zip(runs, expected):
        assert np.ptp(data["v_tot"]) < 1e-6
        sv, co, hr = data["sv_m"], data["qco_m"] * .06, data["hr_m"]
        np.testing.assert_allclose(co, sv * hr / 1000, atol=1e-10)
        changes = [baseline.at_peak(x) for x in (sv, co, data["map_m"], hr)]
        peaks = np.asarray(baseline.PEAKS) * 10
        pre = peaks[:, None] + np.arange(-600, -400)
        np.testing.assert_allclose([x[pre].mean() for x in (sv, co, hr)] + changes,
                                   reference, atol=.001, rtol=0)


if __name__ == "__main__":
    test_maternal_posture()
