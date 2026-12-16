"""Refresh the public model traces in mhr.html after changing the posture solver.

Run python docs/blocks/mhr_response.py from a fetosim checkout. No patient
records are required. Only simulated changes in MHR are included.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'examples'))
from posture_mhr_paths import simulate, T

NAMES = ('full', 'no_release', 'double_effect', 'fixed_vessels',
         'fixed_hr', 'fixed_resistance', 'fixed_tone')


def main():
    page = HERE.parent / 'mhr.html'
    html = page.read_text()
    start = '<script type="application/json" id="traces">'
    assert html.count(start) == 1
    before, rest = html.split(start)
    _, after = rest.split('</script>', 1)
    results = simulate()
    assert len(T) == 1501 and T[600] == 0 and T[0] == -60 and T[-1] == 90
    data = [{k: results[i, k]['hr_m'].round(5).tolist() for k in NAMES} for i in (0, 1)]
    text = json.dumps(data, separators=(',', ':'), allow_nan=False)
    page.write_text(before + start + text + '</script>' + after)


if __name__ == '__main__':
    main()
