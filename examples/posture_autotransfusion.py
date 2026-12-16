"""Blood volume balance for the four baseline contractions, no parameter estimation.

Run from the repository root with python examples/posture_autotransfusion.py.
Each control omits just the indexed pressure pulse. Net flows are integrated
from 90 s before the pulse. These are differences from a paired control, not
tagged blood volumes. Both diagnostic limits start after positional settling.
Use --export DIR for the plot (requires matplotlib) and the mean series in CSV.
The fixed-outlet case changes perfusion too. It is a sensitivity check only.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fetosim.model.posture import baseline as B

L = B.posture
DT = .02
RADIUS = round(90 / DT)
TIME = np.arange(-RADIUS, RADIUS + 1) * DT


def integral(rate):
    """Forward Euler integral through the preceding time step, in mL."""
    return np.r_[0., np.cumsum(rate[:-1]) * DT]


def event(p, full, control, peak):
    center = round(peak / DT)
    w = slice(center - RADIUS, center + RADIUS + 1)
    d = {key: full[key][w] - control[key][w] for key in full}

    def param(name):
        return p[L.IDX[name]]

    # Positive release = loss of blood stored in each uterine compartment.
    ivs = integral(d['q_utv'] - d['q_ivs'])
    myo = integral(d['q_mv'] - d['q_ma'])
    radial = integral(d['q_ivs'] + d['q_ma'] - d['q_ut'])
    incoming = integral(d['q_ut'])
    outgoing = integral(d['q_utv'] + d['q_mv'])
    release = outgoing - incoming
    np.testing.assert_allclose(ivs, d['v_ivs'][0] - d['v_ivs'], atol=1e-7)
    np.testing.assert_allclose(radial, param('X_CRAD') * (d['p_rad'][0] - d['p_rad']), atol=1e-7)
    np.testing.assert_allclose(release, ivs + myo + radial, atol=1e-7)

    # Invert the pressure-volume relations from posture.c. Unstressed volume
    # shifts are included when reconstructing actual stored blood volume.
    def storage(pressure, share, gain):
        volume = param('M_CVEN') * share * d[pressure] - gain * d['dvu']
        return volume - volume[0]

    low, renal = param('X_FVEN_LOW'), param('X_FVEN_REN')
    gl, gr = param('X_GVF_L'), param('X_GVF_R')
    peripheral = storage('p_vl', low, gl) + storage('p_vr', renal, gr)
    central = storage('p_cv', 1 - low - renal, 1 - gl - gr)
    tone = (1 - gl - gr) * (d['dvu'] - d['dvu'][0])
    # qin_m = qco_m + d(hm)/dt. The heart uses the previous step's hm.
    hm = .5 * (d['p_cv'] / param('M_EMIN') + d['map_m'] / param('M_EMAX'))
    prev = .5 * ((full['p_cv'][w.start-1] - control['p_cv'][w.start-1]) / param('M_EMIN')
                 + (full['map_m'][w.start-1] - control['map_m'][w.start-1]) / param('M_EMAX'))
    heart_in = integral(d['qco_m']) + np.r_[prev, hm[:-1]] - prev
    central_in = central + heart_in
    ivc, azygos = integral(d['q_ivc']), integral(d['q_az'])
    upper = central_in - ivc - azygos
    # Independent check via arterial and upper-body balance, allowing tissue storage.
    upper_share = 1 - param('X_FLOW_LOW') - param('X_FLOW_REN')
    art = param('M_CART') * (d['map_m'] - d['map_m'][0])
    upper_in = integral(d['qco_m'] - d['q_bif'] - d['q_ren']) - art
    upper_v = np.diff(upper) / DT
    upper_p = d['p_cv'][:-1] + upper_v * param('M_RTISV') * param('X_TISSCALE') / upper_share
    np.testing.assert_allclose((upper_in - upper)[:-1], param('M_CTIS') * upper_share *
                               (upper_p - upper_p[0]), atol=1e-6)
    return dict(ivs=ivs, myo=myo, radial=radial, release=release, incoming=incoming,
                outgoing=outgoing, peripheral=peripheral, ivc=ivc, azygos=azygos, upper=upper,
                central_in=central_in, heart_in=heart_in, central=central, tone=tone,
                stressed=central + tone, cvp=d['p_cv'], sv=d['sv_m'], co=.06*d['qco_m'],
                map=d['map_m'], hr=d['hr_m'], uterine_in=.06*d['q_ut'],
                uterine_out=.06*(d['q_utv']+d['q_mv']))


def run(pos, freeze=False, fixed_outlet=False):
    p = B.parameters()
    s = L.steady_state(p)
    _, settled, ok = L.run(p, s, 1800, post=L.ramp(1800, 10, 10, pos))
    assert ok
    if fixed_outlet:
        # With the threshold at minus infinity both rvar calls use their
        # resting floors. Diagnostic limit only, never a calibrated setting.
        p[L.IDX['M_P0UTV']] = -np.inf
    if freeze:
        p[L.IDX['X_TAUVU']] = np.inf  # keep posture-specific resting DVU unchanged

    def replay(pressure):
        o, _, ok = L.run(p, settled, 1200, post=pos, put=pressure, out_every=1)
        assert ok and np.ptp(o['v_tot']) < 1e-6
        if fixed_outlet:
            for flow, pressure_key, resistance in [('q_utv', 'p_ivs', 'M_RUTV'), ('q_mv', 'p_myo', 'X_RMV')]:
                np.testing.assert_allclose(o[flow] * p[L.IDX[resistance]], o[pressure_key] - o['p_vl'], atol=1e-9)
        return o

    pressure = B.pressure()
    full = replay(pressure)
    results = []
    for peak in B.PEAKS:
        pulse = 70 * np.exp(-.5 * ((np.arange(pressure.size) * .5 - peak) / 15.) ** 2)
        results.append(event(p, full, replay(pressure - pulse), peak))
    return {k: np.stack([x[k] for x in results]) for k in results[0]}


MODES = [(False, False), (False, True), (True, False)]
NAMES = ['base', 'fixed_outlet', 'fixed_tone']


def export(folder, results):
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / 'autotransfusion.csv'
    fields = list(results[0][0])
    with out.open('w') as f:
        units = dict(hr='bpm', cvp='mmHg', map='mmHg', co='Lmin',
                     uterine_in='Lmin', uterine_out='Lmin')
        labels = [key + '_' + units.get(key, 'mL') for key in fields]
        f.write('posture,scenario,seconds_from_peak,' + ','.join(labels) + '\n')
        for i, pose in enumerate(['left', 'supine']):
            for m, name in enumerate(NAMES):
                outmat = np.column_stack([TIME] + [results[i][m][key].mean(axis=0) for key in fields])
                np.savetxt(f, outmat[::10], fmt=pose + ',' + name + ',%.1f' + ',%.6f' * len(fields))
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib import font_manager
    if any(font.name == 'Avenir Next LT Pro' for font in font_manager.fontManager.ttflist):
        plt.rcParams['font.family'] = 'Avenir Next LT Pro'
    panels = [
        ('release', 'Uterine blood', 'net release', 'mL', (-12, 146), [0, 60, 120]),
        ('outgoing', 'Uterine veins', 'extra outflow', 'mL', (-360, 112), [-300, -200, -100, 0, 100]),
        ('heart_in', 'Heart', 'extra inflow', 'mL', (-125, 155), [-100, 0, 100]),
        ('co', 'CO', 'change', 'L/min', (-0.23, 0.26), [-0.2, 0, 0.2]),
        ('hr', 'MHR', 'change', 'bpm', (-3.05, 0.77), [-3, -2, -1, 0]),
    ]
    ink = '#192F3A'
    soft = '#536975'
    grid = '#DFE7E8'
    colors = [ink, '#007F67', '#C35119']
    styles = ['solid', (0, (5, 1.7)), (0, (1.5, 1.4))]
    fig = plt.figure(figsize=(13.3, 11.7))

    def label(x, y, s, size, cl=ink, weight=400, ha='left'):
        fig.text(x, y, s, ha=ha, va='center', color=cl, fontsize=size, weight=weight)

    def rule(x, x1, y, color, wd, ls='solid'):
        fig.add_artist(Line2D([x, x1], [y, y], transform=fig.transFigure, c=color, lw=wd, ls=ls))
    label(0.027, 0.963, 'Autotransfusion during a contraction', 21, ink, 700)
    label(0.972, 0.963, 'Four paired simulations per posture', 12.5, soft, 400, 'right')
    for i, (x, st) in enumerate([(0.029, 'Base model'), (0.265, 'Fixed uterine venous resistances'), (0.698, 'Fixed systemic venous tone')]):
        rule(x, x + 0.04, 0.912, colors[i], 2.8, styles[i])
        label(x + 0.051, 0.912, st, 12.8, colors[i], 700)
    for i, name in enumerate(['Left lateral', 'Supine']):
        label(0.366 + 0.414 * i, 0.856, name, 15, ink, 700, 'center')
    rule(0.025, 0.975, 0.832, '#ACBDC1', 1)
    for j, (k, title, desc, unit, lim, ticks) in enumerate(panels):
        yc = 0.754 - j * 0.15
        label(0.026, yc + 0.023, title, 13.5, ink, 700)
        label(0.026, yc, desc, 12, soft)
        label(0.026, yc - 0.023, unit, 11.6, soft)
        for i in (0, 1):
            ax = fig.add_axes([0.187 + i * 0.414, yc - 0.059, 0.364, 0.118])
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0)
            ax.tick_params(labelsize=11.2, colors=soft, pad=5)
            ax.set(xlim=(-60, 60), ylim=lim, yticks=ticks, xticks=[-60, -30, 0, 30, 60])
            ax.grid(axis='y', color=grid, lw=0.8)
            ax.axhline(0, color='#ABBCC0', lw=1)
            ax.axvline(0, color='#70868F', lw=1, ls=(0, (2, 2)))
            for m in (2, 1, 0):
                y = results[i][m][k].mean(axis=0)
                ax.plot(TIME, y, color=colors[m], ls=styles[m], lw=2.35 if not m else 2.1)
                ax.scatter(0, y[RADIUS], color=colors[m], s=39, ec='white', lw=0.8, zorder=5)
            if j != len(panels) - 1:
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel('Seconds from TOCO peak', color=soft, fontsize=12.4)
        if j < 4:
            rule(0.025, 0.975, yc - 0.075, grid, 0.85)
    label(0.028, 0.021, 'Each trace subtracts the run without that pulse. Volume differences accumulate from −90 s. Dots mark the TOCO peak.', 11.8, soft)
    fig.savefig(folder / 'autotransfusion.png', dpi=210)
    plt.close(fig)


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()
    results = [[run(pos, *mode) for mode in MODES] for pos in (0, 1)]
    for pose, scenarios in zip(('Left lateral', 'Supine'), results):
        for name, curves in zip(NAMES, scenarios):
            print(pose, name)
            for key, values in curves.items():
                y = values.mean(axis=0)
                print(f'{key:15s} peak {y[RADIUS]:8.3f}   min {y.min():8.3f}   max {y.max():8.3f}')
    if args.export:
        export(args.export, results)
