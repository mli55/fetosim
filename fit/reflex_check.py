"""What the reflex values control, checked where the cord compression is known.

A fit to recordings says little about the reflex values (the gains and time constants of the chemo- and baroreflex):
they are the same for every recording, so they hardly change which recording has more or deeper decelerations. What
they do control is the shape of one deceleration and how successive compressions add up. This module measures that in
two settings where the compression is given, for the published values or any others (`over`, by parameter name).

standard()   four identical contractions (STD_PEAKS: one alone, then three 90 s apart), every one with the cord
             weight at which the first deceleration is STD_DEPTH bpm deep (fit_cord's weight per contraction).
             Reports the first deceleration's length, fall time and recovery time (around its lowest point, while the
             FHR stays VISIBLE bpm or more below rest), the rise above rest before and after it, and "memory": how
             much deeper the fourth deceleration is than the first.
             For comparison, in CTU-UHB (our reading: 1,796 measured decelerations of 20-30 bpm, 5-s average FHR
             against a baseline) the median length is 27 s, the fall 10 s and the recovery 13 s, and the fall after a
             contraction does not depend on the rest before it (rank correlation +0.03 within recordings).
occlusion()  occlusions as in fetal-sheep experiments, no contraction. Complete cord occlusion (OCC mmHg on the cord):
             one of 60 s: lowest FHR as % of baseline, the fall in the first 4 s, the times to 63% of the fall and to
             63% recovery after release; then every 5 and every 2 min: the difference between their lowest FHRs and
             the change in arterial pO2 just before an occlusion. Graded uterine-artery occlusion (the resistance
             R_uta raised 1.5 to 15 times for 120 s): the fall in FHR per % fall in fetal arterial saturation.
             TARGETS gives the value each was compared with, its tolerance and where it comes from. The values were
             read by us from the cited papers and should be checked against them before they are relied on.

    from fetosim.fit import reflex_check as RC
    RC.standard()                       # dict: weight, depths, length, fall, recovery, rise_before, rise_after, memory
    RC.occlusion()                      # dict: nadir_pct, drop4, onset_t63, recovery_t63, interval, po2_cycle, gain
    RC.passed(RC.occlusion())           # how many of the TARGETS are met
    print(RC.report_set('recordings'))  # both checks for one of reflex_fit's sets, with its own pressure pulse

usage: python fit/reflex_check.py [SET] [NAME=value ...]
  SET          published (default), identical or recordings: a set of reflex_fit.SETS, run with its own
               contraction strength and pulse width
  NAME=value   other values by parameter name, e.g. G_KTV=3.5 G_TAUTV=1.0
"""
import sys
from pathlib import Path

import numpy as np

if __name__ == '__main__':                  # run as a script: put the folder holding fetosim/ on sys.path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fetosim.fit import fit_cord as FC
from fetosim.model import simulate as S

STD_PEAKS = np.array([120.0, 360.0, 450.0, 540.0])      # s: one contraction alone, then three 90 s apart
STD_DEPTH = 25.0                # bpm: depth of the first deceleration, set through the cord weight
STD_A = 0.8                     # contraction strength x 70 mmHg (the typical value fit_cord reads in CTU-UHB)
STD_S = 800                     # s simulated
VISIBLE = 5.0                   # bpm below rest: a deceleration lasts while the FHR stays at or beyond this
OCC = 120.0                     # mmHg on the cord: a complete occlusion
RAMP = 3.0                      # s: occluder inflation and deflation
# observation: (target, tolerance, kind, source). kind '=' within tolerance of the target; '<' at most the target;
# '>' at least the target.
TARGETS = dict(
    nadir_pct=(51.5, 4.0, '=', 'lowest FHR in a 60-s occlusion, % of baseline: sheep about 48-55%'),
    drop4=(13.0, 4.0, '=', 'FHR fall in the first 4 s, bpm: 9.7-16.9 (Lear et al. 2020, J Physiol)'),
    onset_t63=(19.5, 6.0, '=', 's to 63% of the fall: time constant 14-25 s (Rivolta et al. 2014, PLoS One e104193)'),
    recovery_t63=(8.5, 4.0, '=', 's to 63% recovery after release: time constant 5-12 s (Rivolta et al. 2014)'),
    interval=(5.0, 0.0, '<', 'lowest FHR with occlusions every 2 min against every 5 min, bpm apart: 78 against 83 '
                             '(Frasch et al. 2011, PLoS One 6:e22100)'),
    po2_cycle=(-1.5, 0.0, '>', 'arterial pO2 before an occlusion, every 2 min minus every 5 min, mmHg: stable '
                               '(Lacan et al. 2023, Sci Rep 13:23050)'),
    gain=(2.5, 1.2, '=', 'FHR fall per % fall in arterial saturation, uterine-artery occlusion: 2.5 +/- 1.2 '
                         '(Baan et al. 1993, J Dev Physiol 19:105)'))
UTA_FACTORS = (1.5, 2.0, 3.0, 5.0, 8.0, 15.0)       # R_uta multipliers of the graded uterine-artery occlusion


def _shape(t, dev, lo, hi):
    """Length, fall and recovery (s) of the deceleration with its lowest point in [lo, hi): the stretch around that
    point where dev (rest - FHR) stays at or beyond VISIBLE."""
    w = np.flatnonzero((t >= lo) & (t < hi))
    n = int(w[np.argmax(dev[w])])
    if dev[n] < VISIBLE:
        return n, 0.0, float('nan'), float('nan')
    a = n
    while a > 0 and dev[a - 1] >= VISIBLE:
        a -= 1
    b = n
    while b < len(dev) - 1 and dev[b + 1] >= VISIBLE:
        b += 1
    dt = t[1] - t[0]
    return n, float((b - a + 1) * dt), float((n - a) * dt), float((b - n) * dt)


def standard(over=None, a=STD_A, sigma=FC.SIGMA):
    """The standard test for the published reflex values, or for the parameter values `over`; a and sigma are the
    strength and width of the contractions' pressure pulse. Returns dict(weight,
    depths (bpm, the four decelerations), length, fall, recovery (s, the first one), rise_before, rise_after (bpm above
    rest in the 45 s before and the 60 s after its lowest point; negative = still below rest), memory (bpm, the fourth
    minus the first), t and dev (time in s and rest - FHR in bpm, every 0.1 s))."""
    n, nb = len(STD_PEAKS), STD_S // 2

    def trace(c):
        o = FC.run(STD_PEAKS, a, np.full(n, c), nb, over, sigma)
        assert o is not None, 'the model run became non-finite'
        return o['t'], o['fhr'][0] - o['fhr']

    first = lambda t, dev: float(dev[(t >= STD_PEAKS[0] - 30) & (t < STD_PEAKS[1] - 30)].max())
    lo, hi = 0.0, FC.C_MAX
    if first(*trace(hi)) < STD_DEPTH:
        c = hi
    else:
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if first(*trace(mid)) < STD_DEPTH else (lo, mid)
        c = 0.5 * (lo + hi)
    t, dev = trace(c)
    ends = list(STD_PEAKS[1:] - 30) + [t[-1]]
    depths = [float(dev[(t >= p - 30) & (t < e)].max()) for p, e in zip(STD_PEAKS, ends)]
    i_low, length, fall, recovery = _shape(t, dev, STD_PEAKS[0] - 30, STD_PEAKS[1] - 30)
    pre, post = (t >= t[i_low] - 45) & (t < t[i_low]), (t > t[i_low]) & (t <= t[i_low] + 60)
    return dict(weight=float(c), depths=depths, length=length, fall=fall, recovery=recovery,
                rise_before=float(-dev[pre].min()), rise_after=float(-dev[post].min()), memory=depths[-1] - depths[0], t=t, dev=dev)


def _occluder(grid, starts, dur):
    """Cord pressure (mmHg) of complete occlusions of `dur` s from each start, with RAMP-s edges."""
    x = np.zeros(len(grid))
    for s in starts:
        x = np.maximum(x, OCC * np.minimum(np.clip((grid - s) / RAMP, 0, 1), np.clip((s + dur - grid) / RAMP, 0, 1)))
    return x


def _t63(t, x, start, x0, x1, rising=False):
    """Seconds after `start` until x has covered 63% of the way from x0 to x1."""
    goal = x0 + 0.63 * (x1 - x0)
    hit = np.flatnonzero((t >= start) & ((x >= goal) if rising else (x <= goal)))
    return float(t[hit[0]] - start) if len(hit) else float('nan')


def _run_occlusions(starts, t_total, over, dur=60.0, uta=None):
    """Run at resting uterine pressure with complete cord occlusions of `dur` s from each start, or, with uta, the
    uterine-artery resistance multiplied by uta over the same times. Returns t, FHR, fetal arterial pO2."""
    P, S0 = FC.resting_state(over)
    grid = np.arange(int(t_total / S.DU) + 1) * S.DU
    step = _occluder(grid, starts, dur)
    kw = dict(pum=step) if uta is None else dict(ruta=1.0 + (uta - 1.0) * step / OCC)
    o, _, ok = S.run_core(P, S0, np.full(len(grid), S.TONE), dt=S.DTS, du=S.DU, out_every=S.OE, **kw)
    assert ok and np.isfinite(o['fhr']).all(), 'the model run became non-finite'
    return o['t'], o['fhr'], o['po2_a']


def _saturation(po2, P):
    """Fetal arterial O2 saturation (%) from pO2 with the model's own fetal dissociation curve."""
    c1, c2 = float(P[S.IDX['O_C1F']]), float(P[S.IDX['O_C2F']])
    g = po2 ** 3 + c2 * po2
    return 100.0 * g / (g + c1)


def _uterine_gain(over):
    """Median FHR fall per % fall in arterial saturation over the graded uterine-artery occlusions whose saturation
    fall is 5 to 40 points (NaN if none)."""
    P, _ = FC.resting_state(over)
    ratios = []
    for k in UTA_FACTORS:
        t, f, p = _run_occlusions([300.0], 900.0, over, dur=120.0, uta=k)
        sat = _saturation(p, P)
        rest, w = (t > 240) & (t < 300), (t >= 300) & (t <= 480)
        dsat, dhr = float(sat[rest].mean() - sat[w].min()), float(f[rest].mean() - f[w].min())
        if 5.0 <= dsat <= 40.0:
            ratios.append(dhr / dsat)
    return float(np.median(ratios)) if ratios else float('nan')


def occlusion(over=None):
    """The sheep occlusion protocols for the published reflex values, or for the parameter values `over`. Returns
    dict(rest, nadir_pct, drop4, onset_t63, recovery_t63, po2_drop_pct, nadir_5min, nadir_2min, interval, po2_cycle,
    gain); see TARGETS for the observations they are compared with."""
    T0 = 300.0
    t, f, p = _run_occlusions([T0], 900.0, over)
    before = (t > T0 - 60) & (t < T0)
    rest, p_rest = float(f[before].mean()), float(p[before].mean())
    nadir = float(f[(t >= T0) & (t <= T0 + 90)].min())
    out = dict(rest=rest, nadir_pct=100 * nadir / rest, drop4=rest - float(np.interp(T0 + 4.0, t, f)),
               onset_t63=_t63(t, f, T0, rest, nadir),
               recovery_t63=_t63(t, f, T0 + 60.0, float(np.interp(T0 + 60.0, t, f)), rest, rising=True),
               po2_drop_pct=100 * (p_rest - float(np.interp(T0 + 60.0, t, p))) / p_rest)
    # every 5 min (four), then every 3 min (four), then every 2 min (five); the first of each phase is left out
    starts = list(300.0 + 300.0 * np.arange(4)) + list(1500.0 + 180.0 * np.arange(1, 5)) + list(2220.0 + 120.0 * np.arange(1, 6))
    t, f, p = _run_occlusions(starts, 3200.0, over)
    low = np.array([f[(t >= s) & (t <= s + 70)].min() for s in starts])
    po2 = np.array([np.interp(s - 2, t, p) for s in starts])
    s = np.array(starts)
    five, two = s < 1500, s >= 2220
    out.update(nadir_5min=float(low[five][1:].mean()), nadir_2min=float(low[two][1:].mean()),
               po2_cycle=float(po2[two][1:].mean() - po2[five][1:].mean()))
    out['interval'] = abs(out['nadir_2min'] - out['nadir_5min'])
    out['gain'] = _uterine_gain(over)
    return out


def passed(obs):
    """Names of the TARGETS that the occlusion() result `obs` meets."""
    ok = []
    for k, (target, tol, kind, _) in TARGETS.items():
        v = obs[k]
        if (kind == '=' and abs(v - target) <= tol) or (kind == '<' and v <= target) or (kind == '>' and v >= target):
            ok.append(k)
    return ok


def report(over=None, a=STD_A, sigma=FC.SIGMA):
    """Both checks as text."""
    st, oc = standard(over, a, sigma), occlusion(over)
    met = passed(oc)
    L = ['Standard test: four identical contractions, cord weight %.2f, first deceleration %.0f bpm' % (st['weight'], st['depths'][0]),
         '  length %.0f s, fall %.0f s, recovery %.0f s (CTU-UHB decelerations of 20-30 bpm: 27, 10, 13 s)' % (st['length'], st['fall'], st['recovery']),
         '  fourth deceleration against the first: %+.0f bpm (CTU-UHB: no dependence on the rest before)' % st['memory'],
         '  rise above rest before / after the first deceleration: %+.0f / %+.0f bpm' % (st['rise_before'], st['rise_after']),
         'Occlusions as in fetal sheep: %d of %d observations met' % (len(met), len(TARGETS))]
    for k, (target, tol, kind, src) in TARGETS.items():
        want = {'=': '%g +/- %g' % (target, tol), '<': 'at most %g' % target, '>': 'at least %g' % target}[kind]
        L.append('  %-13s %7.1f   %-14s %-8s %s' % (k, oc[k], want, 'met' if k in met else 'not met', src))
    return '\n'.join(L)


def report_set(name, **more):
    """report() for one of reflex_fit.SETS ('published', 'identical', 'recordings'), run with the set's own contraction
    strength and pulse width ('published': STD_A and the default width, as report()); more: further parameter values."""
    from fetosim.fit import reflex_fit as RF
    if name == 'published':
        return report(more or None)
    v = RF.SETS[name]
    return report(RF.parameters(v) | more, float(v['a']), float(v['sigma']))


if __name__ == '__main__':
    if '--help' in sys.argv or '-h' in sys.argv:
        print(__doc__)
        sys.exit(0)
    ARGV = sys.argv[1:]
    NAME = ARGV.pop(0) if ARGV and '=' not in ARGV[0] else 'published'
    if NAME not in ('published', 'identical', 'recordings'):
        sys.exit(f'error: unknown set {NAME}; the sets are published, identical and recordings')
    try:
        OVER = {k: float(v) for k, v in (arg.split('=', 1) for arg in ARGV)}
    except ValueError:
        sys.exit('usage: python fit/reflex_check.py [SET] [NAME=value ...]   (python fit/reflex_check.py --help)')
    unknown = [k for k in OVER if k not in S.IDX]
    if unknown:
        sys.exit(f'error: unknown parameter name(s) {", ".join(unknown)}; names are those of model/parameters/jongen2016.json')
    print(report_set(NAME, **OVER))
