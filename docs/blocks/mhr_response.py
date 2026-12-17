"""Rebuild the two simulated posture comparisons in docs/mhr.html.

Run python3 -B docs/blocks/mhr_response.py (NumPy, SciPy and a C compiler).
"""
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
SIGNALS = {'mhr': 'hr_m', 'fhr': 'fhr'}


def simulate(baseline):
    from posture_check import apply_leg_response
    solver = baseline.posture
    trial = json.loads((HERE / 'posture_check.json').read_text())
    apply_leg_response(solver, trial['flowChecks']['positions'][0]['arterial'])
    p = solver.build(design={'g_vl': trial['gradient']}, S_WUM=1., S_GAIN=1.,
                     **trial['settings'])
    initial = solver.steady_state(p)
    traces = {'rest': {}, 'contraction': {}}
    # The public comparison uses one standard pulse centred at 90 seconds.
    start = 2 * (baseline.PEAKS[0] - 90)
    pulse = baseline.pressure()[start:start + 361]
    assert len(pulse) == 361 and np.argmax(pulse) == 180
    for pos, side in enumerate(('left', 'back')):
        rest, settled, ok = solver.run(p, initial, 1800, post=solver.ramp(1800, 10, 10, pos))
        assert ok and np.ptp(rest['p_ut']) == 0
        # posture_check uses 60 s for the left side, 1800 s for the turn.
        endpoint = slice(-120, None) if pos else slice(1, 121)
        rates = [rest[k][endpoint].mean() for k in SIGNALS.values()]
        reference = trial['heartRates']['base' if pos else 'lateral']
        np.testing.assert_allclose(rates, reference, atol=1e-4, rtol=0)
        contraction, _, ok = solver.run(p, settled, 180, post=pos, put=pulse)
        assert ok
        np.testing.assert_allclose(contraction['p_ut'], pulse, atol=1e-8, rtol=0)
        # 10 s on the left, a 10 s turn, then five minutes of rest.
        for name, run, count in [('rest', rest, 641), ('contraction', contraction, 361)]:
            # One shared input per scenario, sampled on the heart rates' 0.5 s grid.
            panel = traces[name]
            pressure = run['p_ut'][:count].round(4).tolist()
            if pos == 0:
                panel['pressure'] = pressure
            else:
                assert pressure == panel['pressure']
            panel[side] = {key: run[signal][:count].round(4).tolist()
                           for key, signal in SIGNALS.items()}
    return traces


def main():
    with tempfile.TemporaryDirectory() as temp:
        shutil.copytree(HERE.parents[1] / 'model' / 'posture', Path(temp) / 'posture',
                        ignore=shutil.ignore_patterns('build', '__pycache__'))
        sys.path.insert(0, temp)
        from posture import baseline
        traces = simulate(baseline)
    page = HERE.parent / 'mhr.html'
    marker = '<script type="application/json" id="traces">'
    before, tail = page.read_text().split(marker)
    after = tail.split('</script>', 1)[1]
    page.write_text(before + marker + json.dumps(traces, separators=(',', ':'), allow_nan=False) + '</script>' + after)


if __name__ == '__main__':
    main()
