"""Fit and check the group means in Humphries 2019, Table 3.

The supine fit also takes two group means from Jeffreys 2006: the fall in
uterine branch flow and the rise in maternal heart rate. Fetal heart rate
is left as a prediction.

python3 -B docs/blocks/posture_check.py (NumPy, SciPy and a C compiler)
The published paired percentage changes are a separate statistic. Do not use
the historical parameters.json preset, which was tuned using supine CO.
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

DOCS = Path(__file__).resolve().parents[1]
# https://doi.org/10.1080/14767058.2018.1478958, accepted manuscript p.21.
# Group means in L/min except stroke volume, converted from litres to mL.
# The row for IVC origin says n=9 while the text reports 8 readable supine scans.
MEANS = {
    'q_orig': ('IVC flow at origin', 1.15, .17),
    'q_ivc': ('IVC flow above renal veins', 2.58, 1.48),
    'qco_m': ('Cardiac output', 5.49, 4.70),
    'q_az': ('Azygos vein flow', .31, .80),
    'q_bif': ('Aortic flow at bifurcation', 1.67, 1.09),
    'sv_m': ('Stroke volume', 80., 60.),
    'aorta_renal': ('Aortic flow above renal veins', 3.67, 3.17),
}
LEFT = ('q_orig', 'q_ivc', 'qco_m', 'q_az', 'q_bif')
SUPINE = ('q_orig', 'q_ivc')
IVC_START = 2.  # Initial guess for each supine multiplier during the joint fit.
# https://doi.org/10.1111/j.1471-0528.2006.01056.x, 14 women at rest, left
# lateral then supine. Mean change in right ascending uterine branch flow at
# five minutes (Results) and in maternal heart rate at 3–5 minutes (Table 1, 76 to 78 bpm).
JEFFREYS = dict(uterine=-.34, mhr=2.)
# 0.5 s samples. The 10 s turn ends at 20 s.
MHR_WINDOW = slice((180 + 20) * 2, (300 + 20) * 2 + 1)
FHR_SAMPLE = (300 + 20) * 2
SUPINE_FIT = ('X_K1', 'X_K2', 'X_RUT_SUP', 'X_BR_GHR')
GRADIENT = 1.5  # mmHg, model design assumption. Not measured by this study.

# The Pages comparison keeps only arterial feedback on maternal heart rate.
# Disable low-pressure feedback, resistance gain and venous volume gain in
# both positions. These switches are fixed before either fit.
HR_ONLY = dict(X_BR_ON=1., X_CP_ON=0., X_BR_GR=0., X_BR_GV=0.)


def apply_leg_response(solver, reference):
    """Carson 2019 Eq. 8 on the leg/pelvic arterial branch of the private Pages build.

    Use the upstream pressure (Carson thesis Fig. 3.1), zero external pressure
    and the fitted lateral mean as reference in this non-pulsatile model.
    """
    src = solver.HERE / 'posture.c'
    if src.resolve().is_relative_to(DOCS.parent) or reference <= 5:
        raise ValueError('Expected a temporary solver and a reference pressure above 5 mmHg')
    code = src.read_text()
    anchor = '    double qtl_a = (p_dist - pt_l)/rtisa_l,'
    assert code.count(anchor) == 1 and 'leg_reference' not in code
    src.write_text(code.replace(anchor, f"""    const double leg_reference = {reference:.17g};
    rtisa_l *= p_dist > 5.0 ? (leg_reference - 5.0)/(p_dist - 5.0) : INFINITY;
""" + anchor))
    solver._lib = None  # Recompile the private copy after fitting the original baseline.


def integrate(p, turn=False):
    p = p.copy()
    state = L.steady_state(p)
    duration = 1800 if turn else 60
    post = L.ramp(duration, 10, 10, 1.) if turn else 0.
    out, _, ok = L.run(p, state, duration, post=post)
    assert ok and np.ptp(out['v_tot']) < 1e-6
    return out


def summarize(out):
    # Default output interval is 0.5 s. qco_m is in mL/s, just like q_*.
    return {k: float(out[k][-120:].mean()) * (.06 if k in LEFT else 1.)
            for k in (*LEFT, 'sv_m', 'map_m', 'hr_m', 'fhr', 'q_ut')}


def simulate(p, turn=False):
    return summarize(integrate(p, turn))


def fit_left(target):
    co = target['qco_m']
    bypass = target['q_bif'] - target['q_orig'] - target['q_az']
    initial = [target['q_ivc']/co, target['q_orig']/co, target['q_az']/co, bypass/co, 1.]

    def build(x):
        renal, origin, azygos, other, arterial = x
        # Keep residual bypass flow positive and the two tissue beds distinct.
        design = dict(f_ivcren=renal, f_orig=origin, f_az=azygos,
                      f_bif=origin + azygos + other, g_vl=GRADIENT, h_ren=.5)
        return L.build(design=design, X_RSYS=arterial, S_WUM=1., S_GAIN=1., **HR_ONLY)

    def error(x):
        got = simulate(build(x))
        return [got[k] / target[k] - 1 for k in LEFT]

    fit = least_squares(error, initial, diff_step=.0005,
                        bounds=([.32, .145, .02, .01, .5], [.55, .25, .1, .10, 3.]))
    assert fit.success and max(abs(fit.fun)) < 1e-5 and not fit.active_mask.any()
    keys = ('renal', 'origin', 'azygos', 'other', 'X_RSYS')
    return build(fit.x), dict(zip(keys[:-1], fit.x[:-1])), dict(zip(keys, initial))


def jeffreys_changes(out, left):
    """Supine minus left lateral at the times Jeffreys 2006 reports."""
    return dict(mhr=float(out['hr_m'][MHR_WINDOW].mean()) - left['hr_m'],
                fhr=float(out['fhr'][FHR_SAMPLE]) - left['fhr'])


def fit_supine(p, target):
    """Solve four supine settings from four group means.

    The two IVC multipliers follow the Humphries flows. The uterine artery
    multiplier follows the Jeffreys fall in uterine flow and the maternal
    heart rate gain follows the Jeffreys rise in heart rate. Neither the
    multiplier nor the gain acts at rest on the left side.
    """
    left = simulate(p)

    def with_x(x):
        v = p.copy()
        v[[L.IDX[k] for k in SUPINE_FIT]] = [*np.exp(x[:3]), x[3]]
        return v

    def error(x):
        out = integrate(with_x(x), turn=True)
        got = summarize(out)
        flows = [got[k] / target[k] - 1 for k in SUPINE]
        uterine = got['q_ut'] / left['q_ut'] / (1 + JEFFREYS['uterine']) - 1
        rate = jeffreys_changes(out, left)['mhr'] / JEFFREYS['mhr'] - 1
        return [*flows, uterine, rate]

    start = [*np.log([IVC_START, IVC_START, 1.5]), p[L.IDX['X_BR_GHR']]]
    fit = least_squares(error, start, diff_step=.002,
                        bounds=([0., 0., 0., .01], [*np.log([5000., 500., 20.]), 3.]))
    assert fit.success and max(abs(fit.fun)) < 1e-5 and not fit.active_mask.any()
    return with_x(fit.x)


def original_rest():
    """Unmodified cm0 (Jongen 2016) before posture was added. It has no position input."""
    params = S.params(S_WUM=1., S_GAIN=1.)
    rest = np.full(61, params[S.IDX['S_PREST']])
    out, _, ok = S.run(rest, du=1., out_every=25, w_um=1., g=1.)
    assert ok
    # Same 60-second window as the fitted model. core.c defines q_co_m = SV / M_T.
    q = out['q_co_m'][-120:].mean()
    values = dict(qco_m=q * .06, sv_m=q * params[S.IDX['M_T']],
                  hr_m=out['mhr'][-120:].mean(), fhr=out['fhr'][-120:].mean())
    # The original circulation has no separate outputs for these four vessels.
    return dict(q_orig=None, q_ivc=None, q_az=None, q_bif=None,
                **{k: round(float(v), 6) for k, v in values.items()})


def flow_checks(p, left, supine):
    """Inputs to the step 2–4 calculations, averaged over the same final minute as the table."""
    def param(key):
        return float(p[L.IDX[key]])

    # At equilibrium the arterial and venous resistances are in series.
    # Only the arterial part varies with the upstream pressure.
    assert param('X_RLEG_SUP') == 1
    scale = param('X_TISSCALE') / param('X_FLOW_LOW')
    arterial = param('M_RTISA') * param('X_RSYS') * scale
    reference = left['p_dist'][-120:].mean()
    # The solver uses mL/s. The tour displays L/min and mmHg·min/L.
    to_l_min = 60 / 1000
    checks = []
    for run in (left, supine):
        def mean(key):
            return float(run[key][-120:].mean())

        lower, renal, central = mean('p_vl'), mean('p_vr'), mean('p_cv')
        # The fit solves both segments together. Verify the resistance ratios
        # independently from the resulting pressures and flows at each endpoint.
        for segment, drop, flow in ((1, lower - renal, 'q_orig'), (2, renal - central, 'q_ivc')):
            multiplier = param(f'X_K{segment}') if run is supine else 1.
            np.testing.assert_allclose(drop / mean(flow), param(f'X_RIVC{segment}') * multiplier)
        pressure_drop = mean('map_m') - lower
        r_low = arterial * (reference - 5) / (mean('p_dist') - 5) + param('M_RTISV') * scale
        legs = pressure_drop / r_low
        uterus = mean('q_ut')
        np.testing.assert_allclose((lower - central) / param('X_RAZ'), mean('q_az'))
        np.testing.assert_allclose(mean('hr_m') * mean('sv_m') / 60, mean('qco_m'))
        np.testing.assert_allclose(pressure_drop / mean('r_ut'), uterus)
        np.testing.assert_allclose(legs + uterus, mean('q_bif'))
        checks.append(dict(lower=lower, renal=renal, central=central, arterial=mean('map_m'),
                           legs=legs * to_l_min, uterus=uterus * to_l_min, legResistance=r_low / to_l_min,
                           uterineResistance=mean('r_ut') / to_l_min))
    return dict(ivcStart=IVC_START, azygosResistance=param('X_RAZ') / to_l_min, positions=checks)


def calculate():
    p, weights, initial = fit_left({k: MEANS[k][1] for k in LEFT})
    apply_leg_response(L, simulate(p)['map_m'])
    frozen = fit_supine(p, {k: MEANS[k][2] for k in SUPINE})
    assert set(np.flatnonzero(p != frozen)) == {L.IDX[k] for k in SUPINE_FIT}
    rest, turn = integrate(p), integrate(frozen, turn=True)
    left, supine = summarize(rest), summarize(turn)
    np.testing.assert_allclose([left[k] for k in LEFT], [MEANS[k][1] for k in LEFT], rtol=1e-5)
    for run in (rest, turn):
        np.testing.assert_allclose(run['m_br'], 1.)
        np.testing.assert_allclose(run['dvu'], 0.)
        np.testing.assert_allclose(run['cp_err'], 0.)
    # The heart animations use only the two simulated endpoints.
    rates = [[round(d[k], 4) for k in ('hr_m', 'fhr')] for d in (left, supine)]
    np.testing.assert_allclose(list(left.values()), list(simulate(frozen).values()), atol=1e-9, rtol=0)
    settings = ('X_RSYS', 'X_RIVC1', 'X_RIVC2', 'X_RAZ', 'X_ROV', 'X_FLOW_LOW', 'X_FLOW_REN',
                'X_K1', 'X_K2', 'X_RUT_SUP', 'X_BR_GHR', 'X_BR_TAU', *HR_ONLY)
    changes = jeffreys_changes(turn, left)
    np.testing.assert_allclose(changes['mhr'], JEFFREYS['mhr'], rtol=1e-4)
    return {
        'gradient': GRADIENT,
        'reference': {k: float(p[L.IDX[k]]) for k in ('X_K1', 'X_K2')},
        'initial': initial,
        'baseResistance': float(p[L.IDX['M_RTISA']]),
        'before': original_rest(),
        'weights': {k: round(float(v), 8) for k, v in weights.items()},
        'uterineChange': round(supine['q_ut'] / left['q_ut'] - 1, 8),
        'heartRates': dict(lateral=rates[0], base=rates[1]),
        'jeffreys': dict(JEFFREYS, model={k: round(v, 4) for k, v in changes.items()}),
        'flowChecks': flow_checks(frozen, rest, turn),
        'settings': {k: round(float(frozen[L.IDX[k]]), 7) for k in settings},
        'map': [round(d['map_m'], 2) for d in (left, supine)],
        'rows': [dict(signal=k, name=name, unit='mL' if k == 'sv_m' else 'L/min',
                      study=[a, b], model=[round(d[k], 6) if k in d else None for d in (left, supine)],
                      used=[k in LEFT, k in SUPINE]) for k, (name, a, b) in MEANS.items()],
    }


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as temp:
        shutil.copytree(DOCS.parent / 'model', Path(temp) / 'fetosim' / 'model',
                        ignore=shutil.ignore_patterns('build', '__pycache__'))
        sys.path.insert(0, temp)
        from fetosim.model import simulate as S
        from fetosim.model.posture import posture as L
        result = calculate()
    target = Path(__file__).with_suffix('.json')
    target.write_text(json.dumps(result, allow_nan=False, separators=(',', ':')) + '\n')
    print(target.name, '· five baseline flows, four supine targets, three supine checks')

    # The standalone comparison needs the same rows but no animation data.
    result.pop('heartRates')
    result.pop('flowChecks')
    result.pop('jeffreys')
    page = DOCS / 'posture_check.html'
    marker = '<script type="application/json" id="results">'
    before, tail = page.read_text().split(marker)
    after = tail.split('</script>', 1)[1]
    page.write_text(before + marker + json.dumps(result, indent=2, allow_nan=False) + '</script>' + after)
