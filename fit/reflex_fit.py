"""Reflex values re-estimated from decelerations: on identical contractions, and on recordings.

Jongen 2016 took the reflex speeds from an adult model and tuned the chemoreceptor curve, the reflex weights and the
effector gains by hand so that one contraction gives a 50 bpm deceleration; none was measured in a fetus. With them a
deceleration of the model is about three times as long as a measured one of the same depth (reflex_check). Here those
values are re-estimated in two ways (SPACE: 11 reflex values, plus the strength and the width of the contraction's
pressure pulse, which the TOCO cannot tell). Everything grounded in human data stays as published (volumes, flows,
oxygen transport, the collapse of the cord and of the uterine vein), and each contraction's cord weight carries the
depth (fit_cord), so that the reflex values are left to explain the shape.

on_identical()   An idealised recording: six identical contractions 3 min apart, all with the same cord weight. The
                 weight is set so that the fifth deceleration is 20, 35 and 50 bpm deep in turn; its fall, rise,
                 length and delay (decel_shape) are compared with the measured decelerations of that depth in
                 CTU-UHB (TYPICAL). A rise of more than 5 bpm before the deceleration and a fall of more than 8 bpm
                 with no cord compression cost extra. Loss 0 = every number at the measured median; each term is in
                 units of the measured spread.
on_recording()   One recording. Every contraction's cord weight is fitted to its measured depth (fit_cord.solve) with
                 the model read as a recording is (decel_shape.as_recorded). Then each measured deceleration of REAL
                 bpm or more is charged for its depth misfit and for its shape misfit, and cord weights above 1 (more
                 pressure on the cord than on the uterus) for their excess. on_recordings() is the mean over
                 recordings.

SETS holds the published values and the two sets fitted this way on CTU-UHB:
  'identical'   search_identical(): the lowest loss among the candidates whose cord weight changes by half or more
                between a 20 and a 50 bpm deceleration (in the very best ones a deceleration is nearly all-or-none
                in the weight). Loss 0.018, against 9.06 for the published values.
  'recordings'  search_recordings() on 60 recordings of one half of CTU-UHB (halves drawn at random within cord pH
                below and from 7.20; recordings with six or more measured decelerations), starting from the published
                values and the best candidates of search_identical, read as recorded, that can also make 80 bpm
                decelerations. Loss 11.0, against 17.8 for the published values and 14.0 for 'identical'.

What the two sets did in our evaluation of CTU-UHB, on the half not used for fitting (numbers in the order published,
'identical', 'recordings'):
  - shape: a typical measured deceleration takes 6 s from half its depth to the lowest point and 6 s back; the model's
    takes 19 and 34 s with the published values, about 7 and 7 s with either fitted set;
  - clinical features (deceleration counts, lowest FHR, FHR spread and six more; mean rank agreement between model
    and recording across recordings, compared where the TOCO is readable): 0.618, 0.600, 0.603 with every
    contraction's cord weight fitted to its own deceleration, and 0.458, 0.415, 0.396 with the weights of the later
    contractions drawn from the first 20 minutes (fit_cord.draw). Neither fitted set is better; drawn, both are worse;
  - reflex_check: successive decelerations add up more (the fourth is 38 and 69 bpm deeper than the first, against
    19; in recordings the fall does not depend on the rest before), and 1 of the 7 sheep observations is met,
    against 2.
So the fitted sets describe the shape of one deceleration better and nothing else. They are here as a record of that
and as a starting point, not as a better model.

    from fetosim.fit import reflex_fit as RF
    RF.on_identical(RF.SETS['identical'])                       # dict: loss and the numbers behind it
    FC.fit(fhr_bins, rows, peaks_s, **RF.cord_fit_args(RF.SETS['recordings']))    # the cord fit with a fitted set
"""
import multiprocessing as mp
import warnings

import numpy as np
import pandas as pd
from scipy.stats import qmc

from fetosim.fit import decel_shape as DS
from fetosim.fit import fit_cord as FC

# name: (lowest, highest value searched, searched on a log scale)
SPACE = {'a': (0.6, 1.25, False),           # contraction pressure, x 70 mmHg: the normal range
         'sigma': (11.0, 25.0, False),      # width of the pressure bell (sd), s: contractions last 45-120 s
         'G_YREFC': (10.0, 18.4, False),    # chemoreceptor set point, mmHg (published 18.1: tuned)
         'G_ETA2C': (0.1, 3.0, True),       # chemoreceptor slope, 1/mmHg (0.52: tuned)
         'G_TAURCH': (0.5, 8.0, True),      # chemoreceptor time constant, s (2: no source)
         'G_KTV': (0.6, 12.0, True),        # vagal heart-period gain (2.4: tuned)
         'G_TAUTV': (0.3, 6.0, True),       # vagal heart-period time constant, s (1.5: adult model)
         'G_WCV': (0.3, 1.0, False),        # chemoreceptor share of the vagal signal; the baroreceptor has the rest (0.75)
         'G_WCS': (0.3, 1.0, False),        # chemoreceptor share of the sympathetic signal (0.75: tuned)
         'baro': (0.25, 1.0, False),        # baroreceptor sensitivity, x the published one (adult / 2; fetal: / 2 to / 8)
         'G_TAURB': (2.0, 16.0, True),      # baroreceptor time constant, s (8: adult model)
         'G_KR': (1.0, 8.0, True),          # peripheral-resistance gain (4.2: tuned)
         'G_KTS': (0.3, 4.0, True)}         # sympathetic heart-period gain (1.2: tuned)
PUBLISHED = dict(a=1.0, sigma=15.0, G_YREFC=18.1, G_ETA2C=0.52, G_TAURCH=2.0, G_KTV=2.4, G_TAUTV=1.5, G_WCV=0.75,
                 G_WCS=0.75, baro=1.0, G_TAURB=8.0, G_KR=4.2, G_KTS=1.2)
SETS = dict(
    published=PUBLISHED,
    identical=dict(a=0.9987950113601982, sigma=11.305820571258664, G_YREFC=14.313224561885, G_ETA2C=0.4707448790666995,
               G_TAURCH=0.6920033474753928, G_KTV=1.8551538535249703, G_TAUTV=2.642110071242896,
               G_WCV=0.9175243165344, G_WCS=0.4552955185063183, baro=0.5585407020989805,
               G_TAURB=2.1445253047637025, G_KR=2.441278466590786, G_KTS=0.445534647271992),
    recordings=dict(a=1.1438410224464883, sigma=18.870790569213348, G_YREFC=12.028996637214137,
                    G_ETA2C=0.3167504004305145, G_TAURCH=0.5901204275572686, G_KTV=11.3071075565309,
                    G_TAUTV=0.9206098708306477, G_WCV=0.914749038526104, G_WCS=0.9924796593577077,
                    baro=0.4209317309860823, G_TAURB=11.216741400378885, G_KR=1.4483841379893423,
                    G_KTS=1.1774469188994758))
ETA2B = -0.06                               # published baroreceptor slope

# ---- identical contractions
PEAKS = 120.0 + 180.0 * np.arange(6)        # s: six contractions 3 min apart; the fifth is read
NB = int(PEAKS[-1] / 2) + 90                # 2-s bins simulated
READ = 4
WEIGHTS = np.array([0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.4, 2.0, 3.0])    # cord weights of the depth table
DEPTHS = (20.0, 35.0, 50.0)                 # bpm
# Measured decelerations of CTU-UHB within 5 bpm of each depth: median and interquartile range of each number (s),
# and how many there were. Read by us with decel_shape.measured against the baseline of the team's FHR tracer.
TYPICAL = {20.0: dict(fall=(8.5, 12.75), rise=(10.75, 16.5), length=(23.0, 25.625), delay=(16.25, 42.75), n=2191),
           35.0: dict(fall=(12.25, 18.0), rise=(14.25, 21.25), length=(32.5, 35.5), delay=(16.75, 43.0), n=1329),
           50.0: dict(fall=(15.0, 20.25), rise=(16.0, 24.75), length=(38.0, 34.25), delay=(18.75, 42.75), n=917)}
IQR_TO_SD = 1.35                            # a spread is the interquartile range / 1.35
RISE_FREE, NO_CORD_FREE, NO_CORD_SCALE = 5.0, 8.0, 4.0      # bpm: what costs nothing, see on_identical()
MISSING = 25.0                              # cost of a depth the model cannot reach, or of a number it cannot give
DRAWS_IDENTICAL = 12                            # draws of the variability when on_identical() reads the model as recorded

# ---- recordings
REAL = 15.0                                 # bpm: a measured deceleration that is charged
SCALE = dict(fall=9.0, rise=12.0, length=19.0, delay=30.0)      # measured spread at a given depth, s
WEIGHT = dict(fall=1.0, rise=1.0, length=1.0, delay=0.5)
DEPTH_SCALE = 5.0                           # bpm
HUBER = 1.5                                 # misfits beyond this many spreads count linearly, not squared
NO_SHAPE = 2.0                              # a number the model cannot give costs as much as a misfit of this many spreads
CLOSE = 3.0                                 # bpm: a deceleration is reproduced if the model's depth is this close
DRAWS = 6                                   # draws of the variability per model run
_JOB = {}


def parameters(values):
    """Model parameters (by name, for fit_cord's `over`) of a set of values over SPACE. Each pair of reflex weights
    keeps summing to 1, as in the paper; `baro` scales the baroreceptor slope."""
    o = {k: float(values[k]) for k in ('G_YREFC', 'G_ETA2C', 'G_TAURCH', 'G_KTV', 'G_TAUTV', 'G_TAURB', 'G_KR', 'G_KTS')}
    o.update(G_WCV=float(values['G_WCV']), G_WBV=1.0 - float(values['G_WCV']), G_WCS=float(values['G_WCS']),
             G_WBS=1.0 - float(values['G_WCS']), G_ETA2B=ETA2B * float(values['baro']))
    return o


def cord_fit_args(values):
    """The arguments that make fit_cord.fit use a set of values: its parameters, pulse strength and pulse width."""
    return dict(over=parameters(values), a=float(values['a']), sigma=float(values['sigma']))


def _seed(values):
    """A fixed number per set of values, so that every cord weight of one set meets the same variability."""
    return abs(hash(tuple(round(float(values[k]), 6) for k in SPACE))) % (2 ** 32)


def _fifth(values, c, blocks, seed):
    """The fifth deceleration of the identical contractions at cord weight c: decel_shape's numbers plus the highest
    FHR above rest in the 45 s before its lowest point. None if the run is non-finite."""
    o = FC.run(PEAKS, float(values['a']), np.full(len(PEAKS), float(c)), NB, parameters(values), float(values['sigma']))
    if o is None:
        return None
    t, f = o['t'], o['fhr']
    rest = float(f[0])
    if blocks is None:
        fe = DS.read(t, rest - f, PEAKS).iloc[READ]
    else:
        fe = DS.as_recorded(t, f, rest, PEAKS, blocks, np.random.default_rng(seed), draws=DRAWS_IDENTICAL).iloc[READ]
    n = int(np.argmin(np.where((t >= PEAKS[READ] - 30) & (t < PEAKS[READ] + 120), f, np.inf)))
    before = (t >= t[n] - 45) & (t < t[n])
    return dict(depth=float(fe.depth), fall=float(fe.fall), rise=float(fe.rise), length=float(fe.length),
                delay=float(fe.delay), rise_before=float(f[before].max() - rest))


def on_identical(values, blocks=None):
    """Loss of a set of values on the identical contractions, with the numbers behind it. blocks: stretches of
    measured variability (decel_shape.calm_blocks); with them the model is read as a recording is, without them as it
    is. Returns dict(loss, status, no_cord (bpm, the fall with no cord compression), deepest (bpm), and for each depth
    D of DEPTHS: dD_c (the cord weight), dD_depth, dD_fall, dD_rise, dD_length, dD_delay, dD_rise_before).
    status is 'ok', 'unstable' or 'no steady state' (then the loss is NaN)."""
    out, seed = {}, _seed(values)
    try:
        grid = [_fifth(values, c, blocks, seed) for c in WEIGHTS]
        clean0 = grid[0] if blocks is None else _fifth(values, 0.0, None, seed)    # no compression: read as it is
    except (RuntimeError, AssertionError, ValueError, FloatingPointError):
        return dict(loss=float('nan'), status='no steady state')
    if clean0 is None or any(g is None for g in grid):
        return dict(loss=float('nan'), status='unstable')
    depth = np.maximum.accumulate([g['depth'] for g in grid])
    out.update(no_cord=clean0['depth'], deepest=float(depth[-1]))
    loss, parts = 0.0, 0
    for D in DEPTHS:
        tag = 'd%d' % D
        if depth[-1] < D:
            out[tag + '_c'] = float('nan')
            loss += MISSING
            parts += 1
            continue
        c = float(np.interp(D, depth + 1e-9 * np.arange(len(depth)), WEIGHTS))
        r = _fifth(values, c, blocks, seed)
        if r is None:
            return dict(loss=float('nan'), status='unstable')
        out[tag + '_c'] = c
        out.update({tag + '_' + k: v for k, v in r.items()})
        for k in ('fall', 'rise', 'length'):
            med, iqr = TYPICAL[D][k]
            loss += ((r[k] - med) / (iqr / IQR_TO_SD)) ** 2 if np.isfinite(r[k]) else MISSING
            parts += 1
        med, iqr = TYPICAL[D]['delay']
        loss += 0.5 * ((r['delay'] - med) / (iqr / IQR_TO_SD)) ** 2
        loss += (max(0.0, r['rise_before'] - RISE_FREE) / RISE_FREE) ** 2
        parts += 1
    loss = loss / parts + (max(0.0, out['no_cord'] - NO_CORD_FREE) / NO_CORD_SCALE) ** 2
    return out | dict(loss=float(loss), status='ok')


def huber(r):
    """r^2 / 2 up to HUBER, linear beyond."""
    a = np.abs(r)
    return np.where(a <= HUBER, 0.5 * r ** 2, HUBER * (a - 0.5 * HUBER))


def on_recording(values, peaks_s, nb, measured, blocks, seed=0):
    """Loss of a set of values on one recording. peaks_s: contraction peaks, s; nb: 2-s bins to simulate; measured:
    decel_shape.measured of the recording on the same clock; blocks: stretches of its variability (calm_blocks; of
    other recordings if it has too few); seed: fixes the variability, so that every run of this recording meets the same.
    Returns dict(loss, shape, reproduced, capped, over1, n, c): the loss; the mean shape misfit of the reproduced
    decelerations; the shares of measured decelerations reproduced (depth within CLOSE bpm, with a shape) and deeper
    than the model reaches; the share of compressed contractions with a weight above 1; the number of measured
    decelerations; the cord weights. loss is NaN when a run failed or the recording has no deceleration of REAL bpm."""
    pk = np.asarray(peaks_s, float)
    over, a, sigma = parameters(values), float(values['a']), float(values['sigma'])
    last = {}

    def depths(c):
        o = FC.run(pk, a, c, nb, over, sigma)
        if o is None:
            return None
        last['mod'] = DS.as_recorded(o['t'], o['fhr'], float(o['fhr'][0]), pk, blocks, np.random.default_rng(seed), DRAWS)
        return last['mod'].depth.to_numpy(float)

    nan = dict(loss=float('nan'), shape=float('nan'), reproduced=float('nan'), capped=float('nan'), over1=float('nan'), n=0)
    try:
        got = FC.solve(depths, measured.depth.to_numpy(float), pk)
    except (RuntimeError, AssertionError, ValueError, FloatingPointError):
        got = None
    if got is None:
        return nan
    mod, capped = last['mod'], got['capped']
    real = ((measured.depth >= REAL) & (measured.seen >= DS.MIN_SEEN)).to_numpy()
    if not real.any():
        return nan | dict(c=got['ran'])
    shape = np.zeros(len(pk))
    for k, scale in SCALE.items():
        miss = huber(((mod[k] - measured[k]) / scale).to_numpy(float))
        shape += WEIGHT[k] * np.nan_to_num(miss, nan=float(huber(np.array(NO_SHAPE))))
    depth = huber(np.nan_to_num(((mod.depth - measured.depth) / DEPTH_SCALE).to_numpy(float), nan=10.0))
    ok = real & ~capped & ((mod.depth - measured.depth).abs() <= CLOSE).to_numpy() & mod.length.notna().to_numpy()
    pressed = got['ran'][got['ran'] > 0]
    excess = float(np.mean(np.clip(pressed - 1.0, 0, None) ** 2)) if len(pressed) else 0.0
    return dict(loss=float((depth + shape)[real].mean()) + excess,
                shape=float(shape[ok].mean()) if ok.any() else float('nan'),
                reproduced=float(ok[real].mean()), capped=float(capped[real].mean()),
                over1=float((pressed > 1).mean()) if len(pressed) else 0.0, n=int(real.sum()), c=got['ran'])


def on_recordings(values, recordings):
    """Mean of on_recording over recordings (each a dict of its arguments: peaks_s, nb, measured, blocks and
    optionally seed). Returns dict(loss, shape, reproduced, capped, over1, failed): means over the recordings with a
    loss, and how many had none."""
    rows = [on_recording(values, **rec) for rec in recordings]
    d = pd.DataFrame([{k: v for k, v in r.items() if k != 'c'} for r in rows])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        out = {k: float(np.nanmean(d[k])) for k in ('loss', 'shape', 'reproduced', 'capped', 'over1')}
    return out | dict(failed=int(d.loss.isna().sum()))


def candidates(n, seed, around=None, pad=0.15):
    """n sets of values from a scrambled Sobol sequence: over SPACE, or over the box that holds the sets `around`
    (a list of dicts), widened by `pad` of its size on each side (plus 1% of the whole range, 0.03 on a log scale)
    and kept inside SPACE."""
    box = dict(SPACE)
    if around is not None:
        for k, (lo, hi, log) in SPACE.items():
            v = np.array([float(c[k]) for c in around])
            a, b = (np.log(v.min()), np.log(v.max())) if log else (v.min(), v.max())
            w = pad * (b - a) + (0.03 if log else 0.01 * (hi - lo))
            a, b = (np.exp(a - w), np.exp(b + w)) if log else (a - w, b + w)
            box[k] = (max(lo, float(a)), min(hi, float(b)), log)
    out = []
    for u in qmc.Sobol(d=len(box), scramble=True, seed=seed).random(n):
        out.append({k: float(np.exp(np.log(lo) + x * (np.log(hi) - np.log(lo)))) if log else float(lo + x * (hi - lo))
                    for x, (k, (lo, hi, log)) in zip(u, box.items())})
    return out


def _identical_job(values):
    return dict(values) | on_identical(values, _JOB.get('blocks'))


def _recordings_job(values):
    return dict(values) | on_recordings(values, _JOB['recordings'])


def _map(job, cands, jobs):
    if jobs <= 1:
        return [job(c) for c in cands]
    with mp.get_context('fork').Pool(jobs) as pool:          # fork: the workers see _JOB without copying it
        return pool.map(job, cands, chunksize=max(1, len(cands) // (8 * jobs)))


def search_identical(n=16384, seed=17, jobs=1, blocks=None):
    """on_identical() for n candidates over SPACE: a DataFrame, the lowest loss first, with `spread` = how much the cord
    weight changes between a 20 and a 50 bpm deceleration, relative to its 35 bpm value. SETS['identical'] is the first
    row with a spread of 0.5 or more. About 40 CPU-minutes with the default n."""
    _JOB['blocks'] = blocks
    FC.resting_state()
    d = pd.DataFrame(_map(_identical_job, candidates(n, seed), jobs))
    d = d[d.status == 'ok'].sort_values('loss').reset_index(drop=True)
    d['spread'] = (d.d50_c - d.d20_c) / d.d35_c
    return d


def search_recordings(recordings, start, n=60, seed=2026, jobs=1, keep=8):
    """on_recordings() for the sets `start` (a list of dicts over SPACE, e.g. the best of search_identical that can make
    80 bpm decelerations, plus PUBLISHED), then for n more in the box around the `keep` best of them. A DataFrame,
    the lowest loss first; SETS['recordings'] is the first row of such a search."""
    _JOB['recordings'] = recordings
    FC.resting_state()
    first = pd.DataFrame(_map(_recordings_job, list(start), jobs))
    best = first.sort_values('loss').head(keep)[list(SPACE)].to_dict('records')
    more = pd.DataFrame(_map(_recordings_job, candidates(n, seed, around=best), jobs))
    return pd.concat([first, more], ignore_index=True).sort_values('loss').reset_index(drop=True)
