"""Separate net uterine volume release, cardiac and vascular reflexes.

From the repository root run python examples/posture_mhr_paths.py.
Use --export DIR to write event averages. No measured signals or optimization.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fetosim.model.posture import baseline as B

L = B.posture
DT = 0.02
T = np.arange(-600, 901) / 10
INDICES = 10 * np.asarray(B.PEAKS)[:, None] + np.arange(-600, 901)
KEYS = ['hr_m', 'map_m', 'sv_m', 'qco_m', 'p_cv', 'q_ut', 'dvu', 'm_br']
UNITS = ['bpm', 'mmHg', 'mL', 'Lmin', 'mmHg', 'Lmin', 'mL', 'ratio']
CONFIG = {
    # Fraction diverted to unstressed volume, freeze HR, freeze both vessels,
    # optionally freeze resistance or venous tone individually.
    'full': (False, False, False),
    'double_effect': (-1, False, False),
    'no_release': (True, False, False),
    'no_reflex': (False, True, True),
    'neither': (True, True, True),
    'fixed_vessels': (False, False, True),
    'fixed_resistance': (False, False, False, True, False),
    'fixed_tone': (False, False, False, False, True),
    'fixed_hr': (False, True, False),
    'no_release_fixed_vessels': (True, False, True),
}


def align(x):
    events = x[::5][INDICES]
    return (events - events[:, :200].mean(axis=1, keepdims=True)).mean(axis=0)


def replay(p, state, pos, cancel, hold_hr, hold_vascular, hold_r=False, hold_v=False):
    p = p.copy()
    if hold_hr:
        # Only freeze the cardiac effector. Keep pressure sensing for the vessels.
        err = p[L.IDX['X_MAPSET']] - state[L.SI['XB']]
        p[L.IDX['X_HRM0']] += p[L.IDX['X_BR_GHR']] * err
        p[L.IDX['X_BR_GHR']] = 0.
    if hold_vascular or hold_r:
        p[L.IDX['X_BR_TAUR']] = np.inf
    if hold_vascular or hold_v:
        p[L.IDX['X_TAUVU']] = np.inf
    time = np.arange(60001) * DT
    pressure = np.interp(time, np.arange(2401) * .5, B.pressure())
    # vpool increases local unstressed capacity. At diversion 1 the exact volume
    # leaving the uterus (including subsequent refill) is sequestered locally,
    # cancelling its contribution to stressed venous volume at every step.
    # A diversion of -1 doubles the effective shift for sensitivity only.
    # This changes capacity. It does not inject blood or change uterine size.
    # This retains the uterine pressure and resistance equations. It does not
    # force the same uterine flow, since venous pressure feeds back on flow.
    pool = np.zeros_like(pressure)
    for iteration in range(30):
        o, _, ok = L.run(p, state, 1200, post=pos, put=pressure, vpool=pool,
                         du=DT, dt=DT, out_every=1)
        assert ok and np.ptp(o['v_tot']) < 1e-6
        rate = o['q_utv'] + o['q_mv'] - o['q_ut']
        release = np.r_[0., np.cumsum(rate[:-1]) * DT]
        if not cancel or np.max(np.abs(cancel * release - pool)) < 1e-7:
            break
        pool = cancel * release
    else:
        raise RuntimeError('Uterine volume cancellation did not converge')
    if cancel:
        # Independently reconstruct storage from the IVS, radial and
        # myometrial states (integrating only the latter).
        radial = p[L.IDX['X_CRAD']] * (o['p_rad'][0] - o['p_rad'])
        myo = np.r_[0., np.cumsum((o['q_mv'] - o['q_ma'])[:-1]) * DT]
        np.testing.assert_allclose(release, o['v_ivs'][0] - o['v_ivs'] + radial + myo,
                                   rtol=0, atol=1e-7)
    if hold_hr:
        assert np.ptp(o['hr_m']) == 0
    if hold_vascular or hold_r:
        assert np.ptp(o['m_br']) == 0
    if hold_vascular or hold_v:
        assert np.ptp(o['dvu']) == 0
    curves = {k: align(o[k]) * (.06 if k in ('q_ut', 'qco_m') else 1.) for k in KEYS}
    curves['available'] = align(release - pool)
    return curves, o


def simulate():
    results = {}
    for pos, reference in enumerate(B.traces()):
        p = B.parameters()
        initial = L.steady_state(p)
        _, state, ok = L.run(p, initial, 1800, post=L.ramp(1800, 10, 10, pos))
        assert ok
        for name, args in CONFIG.items():
            curves, data = replay(p, state, pos, *args)
            results[pos, name] = curves
            if name == 'full':
                for k in KEYS:
                    np.testing.assert_allclose(data[k][::5], reference[k], rtol=0, atol=1e-8)
            for k in KEYS:
                np.testing.assert_allclose(data[k][0], reference[k][0], rtol=0, atol=1e-8)
        for name in ('no_reflex', 'neither', 'fixed_hr'):
            assert np.max(np.abs(results[pos, name]['hr_m'])) < 1e-8
        for name in ('no_release', 'neither', 'no_release_fixed_vessels'):
            assert np.max(np.abs(results[pos, name]['available'])) < 1e-6
    return results


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()
    results = simulate()
    print('Condition, MHR at peak/minimum/time/+35s/+60s, peak MAP/SV/CO/CVP/uterine inflow/available volume')
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    for (pos, name), y in results.items():
        h = y['hr_m']
        print(pos, name, np.round([h[600], h.min(), T[h.argmin()], h[950], h[1200]]
                                  + [y[k][600] for k in KEYS[1:6] + ['available']], 4))
        if args.export:
            labels = [k + '_' + u for k, u in zip(KEYS, UNITS)] + ['available_mL']
            table = np.column_stack([T] + [y[k] for k in KEYS + ['available']])
            side = 'supine' if pos else 'left'
            np.savetxt(args.export / f'{side}_{name}.csv', table, delimiter=',',
                       header='time_s,' + ','.join(labels), fmt='%.9g', comments='')
