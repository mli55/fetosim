"""Refresh the MHR samples in scope.json from a local research_log checkout.

Run python mhr.py /path/to/research_log, then python build.py. The normal
offline page build only needs the checked-in samples.
"""
import json
import sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root))
from models.posture_lpm import posture as model

outputs = root / 'experiments/maternal_posture_model_2026-12-15/outputs'
base = json.loads((outputs / 'fit.json').read_text())['+ cardiopulmonary reflex']
refit = json.loads((outputs / 'explore.json').read_text())['extra R, legs and uterus']['x']
page = Path(__file__).with_name('scope.json')
source = page.read_text()
rates = json.loads(source)['heartRates']
duration = 1800
trace = dict(seconds=duration, interval=0.5, turn=[10, 20])
for key in ('lateral', 'base', 'extra'):
    k1, k2, g, r = refit if key == 'extra' else (base['K1'], base['K2'], base['g_vl'], 1)
    p = model.build(design=dict(g_vl=g), X_K1=k1, X_K2=k2, X_RLEG_SUP=r, X_RUT_SUP=r)
    post = model.ramp(duration, 10, 10, float(key != 'lateral'))
    result, _, ok = model.run(p, model.steady_state(p), duration, post=post)
    values = result['hr_m']
    assert ok and len(values) == duration / trace['interval'] + 1
    assert round(float(values[-120:].mean()), 1) == rates[key][0]
    # Store the constant tail once, after rounding to 0.0001 bpm.
    samples = values.round(4).tolist()
    while len(samples) > 1 and samples[-2] == samples[-1]:
        samples.pop()
    trace[key] = samples

# Keep each trace on a single line without reformatting the study records.
lines = [f'      "{k}": {json.dumps(v)}' for k, v in trace.items()]
block = '    "mhrTrace": {\n' + ',\n'.join(lines) + '\n    },\n'
start = source.index('  "heartRates": {')
end = source.index('\n    "lateral": [', start) + 1
updated = source[:source.index('\n', start)+1] + block + source[end:]
assert json.loads(updated)['heartRates'] == dict(rates, mhrTrace=trace)
page.write_text(updated)
