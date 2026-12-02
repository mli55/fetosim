"""Fit the cord compression of each contraction, with the published physiology kept as it is.

fit_window and fit_depth give a recording one cord-compression weight for all of its contractions. Recordings do not
look like that: a deceleration follows some contractions and not others (in CTU-UHB about half of them in a typical
recording), so one weight leaves the model with a deceleration after nearly every contraction or after hardly any.
Here every contraction k has a weight of its own, c_k: while it lasts, the pressure on the cord is
c_k x (p_ut - p_rest), which is Jongen 2016 B(2) with w_um = c_k. c_k = 0 is no cord compression (the contraction
still acts through the placenta, A(7)); c_k = 1 is the published model. No model parameter is changed.

  rest  FHR baseline of the fit rows (the median of the baseline there);
  a     contraction strength (pulse height a x 70 mmHg), which the TOCO cannot tell. With no cord compression the
        model still falls a little at every contraction, through the placenta. The contractions whose measured fall is
        under MIN_FALL bpm show how much of that a recording allows: a is the value of A_GRID at which the model's fall
        without compression is closest to theirs (median against median; a = 1 with fewer than MIN_CALM of them);
  c_k   for every contraction that can be read in the fit rows, the weight at which the model's fall after it equals
        the measured fall: read off the recording's own table of fall against weight (C_GRID), then corrected
        CORRECT times on the recording's own run, because neighbouring contractions interact. A measured fall under
        MIN_FALL bpm (within beat-to-beat variability) gives c_k = 0; a fall deeper than the model reaches gives C_MAX.

The fall after a contraction is read the same way on the measured and on the model trace (falls): the largest fall
below the baseline, on a 6-s moving average of the 2-s bins, from BEFORE s before the peak to AFTER s after it (cut
GAP s before the next peak). c_k is the only number set per contraction, so it takes up everything that made that fall
as deep as it was; it is a cord compression only as far as the model's other routes are right.

A contraction that was not fitted (after the fit rows, or unreadable) has no weight. draw() gives it the weight of a
fitted contraction picked at random, so that a recording keeps its own mix of compressed and uncompressed
contractions. That is a stand-in, not physiology: which contraction compresses the cord is not known beforehand, and
in CTU-UHB the mix shifts as labour goes on (the falls of the first 20 minutes tell those of the last 30 only weakly).

With other reflex values (reflex_fit) the same fit runs with their own pulse: fit(..., over=, a=, sigma=). solve() is
the part that turns measured falls into weights; reflex_fit uses it with another reading of the fall.

    from fetosim.fit import fit_cord as FC
    res = FC.fit(fhr_bins, rows, peaks_s)                 # dict: a, rest, c, target, depth, capped, nb
    c = FC.draw(res['c'], np.random.default_rng(0))[0]    # a weight for every contraction
    fhr = res['rest'] + FC.deviation(peaks_s, res['a'], c, len(fhr_bins))     # model FHR on the recording's baseline
"""
import numpy as np
import pandas as pd

from fetosim.input.ctg_signals import DT
from fetosim.input.toco_to_pressure import SIGMA, time_grid
from fetosim.model import simulate as S

C_GRID = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.4, 2.0, 3.0])     # cord weights of the table
A_GRID = np.array([0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25])     # contraction strengths tried: 42-88 mmHg above the tone
C_MAX = float(C_GRID[-1])       # deeper falls than this weight gives are beyond the model (about 78 bpm)
MIN_FALL = 10.0                 # bpm: a smaller measured fall is read as no cord compression
MIN_CALM = 3                    # contractions with a fall under MIN_FALL needed to read a
CORRECT = 2                     # correction passes on the recording's own run
BEFORE, AFTER, GAP = 30.0, 120.0, 15.0      # a contraction's window around its peak, s
SMOOTH = 3                      # bins of the moving average the falls are read on (6 s)
MIN_SEEN = 0.5                  # share of a window's bins that must be present to read its fall
SLOW_S = 600                    # default baseline: centred rolling median over this many seconds (as fit_depth)
POOL_S = 1200.0                 # an unreadable contraction between fitted ones takes the median weight of this long before

_REST = {}


def resting_state(over=None):
    """Parameter vector and resting state with the cord weight w_um at 0 (the cord pressure is an input of its own).
    over: other parameter values by name, e.g. dict(G_KTV=3.0); their steady state is computed once and kept."""
    over = dict(over or {})
    key = tuple(sorted((k, float(v)) for k, v in over.items()))
    if key not in _REST:
        P = S.params(S_WUM=0.0, **over)
        if over:
            S0 = S.steady_state(P)
            P[S.IDX['MR_SBP_OFF']] = P[S.IDX['MR_SW']] - S.maternal_pa(S0, P)       # as S.run: rest stays a steady state
        else:
            S0 = S.steady()
        _REST[key] = (P, S0)
    return _REST[key]


def merged_pulses(peaks_s, t_grid, height, tone=S.TONE, rel=None, sigma=SIGMA):
    """toco_to_pressure.pulses, except that where bells overlap the pressure is the highest of them, not their sum.
    Two peaks under a minute apart are mostly two humps of one contraction; summed, the bells would make it stronger
    than its neighbours. Bells 40 s or more apart barely add, so for separate contractions this equals pulses()."""
    rel = np.ones(len(peaks_s)) if rel is None else np.asarray(rel, float)
    p = np.zeros(len(t_grid))
    for tp, r in zip(peaks_s, rel):
        np.maximum(p, height * r * np.exp(-0.5 * ((t_grid - tp) / sigma) ** 2), out=p)
    return tone + p


def pressures(peaks_s, nb, a, c, sigma=SIGMA):
    """Uterine and cord pressure on the input grid of an nb-bin run: contraction k raises the uterine pressure by
    a x 70 mmHg (a bell of sd sigma s) and presses on the cord with c_k times that (B(2) with a weight per
    contraction)."""
    tg = time_grid(nb); pk = np.asarray(peaks_s, float)
    return (merged_pulses(pk, tg, a * S.P_CON, sigma=sigma),
            merged_pulses(pk, tg, a * S.P_CON, tone=0.0, rel=c, sigma=sigma))


def run(peaks_s, a, c, nb, over=None, sigma=SIGMA):
    """Core output (dict of traces every 0.1 s, see simulate.OUT) for contractions at peaks_s (s) with strength a,
    pulse width sigma and cord weights c (one per contraction) over nb 2-s bins from rest; None if the run is
    non-finite."""
    P, S0 = resting_state(over)
    put, pum = pressures(peaks_s, nb, a, c, sigma)
    o, _, ok = S.run_core(P, S0, put, dt=S.DTS, du=S.DU, pum=pum, out_every=S.OE)
    return o if ok and np.isfinite(o['fhr']).all() else None


def deviation(peaks_s, a, c, nb, over=None, sigma=SIGMA):
    """Model FHR minus its resting rate on nb 2-s bins (negative in a deceleration); None if the run is non-finite."""
    o = run(peaks_s, a, c, nb, over, sigma)
    if o is None:
        return None
    per = int(round(DT / (S.DTS * S.OE)))
    return o['fhr'][:nb * per].reshape(nb, per).mean(1) - o['fhr'][0]


def slow_baseline(y):
    """FHR bins -> their centred 10-min rolling median (NaN bins ignored). A stand-in for a proper baseline."""
    return pd.Series(y).rolling(SLOW_S // DT, center=True, min_periods=1).median().to_numpy()


def windows(peaks_s):
    """(start, end) in s of each contraction's window: BEFORE s before its peak to AFTER s after it, cut GAP s before
    the next peak (and never ending sooner than GAP s after its own)."""
    pk = np.asarray(peaks_s, float)
    out = []
    for i, p in enumerate(pk):
        hi = p + AFTER
        if i + 1 < len(pk):
            hi = min(hi, pk[i + 1] - GAP)
        out.append((p - BEFORE, max(hi, p + GAP)))
    return out


def falls(dev, peaks_s):
    """Largest fall below the baseline after each contraction, bpm: 0 when the FHR does not fall, NaN when fewer than
    MIN_SEEN of the window's bins are present. dev = baseline - FHR on 2-s bins from time 0 (NaN = missing), read as a
    SMOOTH-bin moving average; bins before the start or beyond the end of dev count as missing."""
    dev = np.asarray(dev, float)
    sm = pd.Series(dev).rolling(SMOOTH, center=True, min_periods=1).mean().to_numpy()
    sm[~np.isfinite(dev)] = np.nan
    t = (np.arange(len(dev)) + 1) * DT                       # a bin's value is known at its end
    out = np.full(len(peaks_s), np.nan)
    for k, (lo, hi) in enumerate(windows(peaks_s)):
        i0, i1 = np.searchsorted(t, [lo, hi])
        d = sm[i0:i1]
        if np.isfinite(d).sum() >= max(1.0, MIN_SEEN * (hi - lo) / DT):
            out[k] = max(float(np.nanmax(d)), 0.0)
    return out


def _invert(target, tab_k):
    """Weight giving a fall of `target` on one contraction's table of fall against C_GRID (made non-decreasing)."""
    d = np.maximum.accumulate(tab_k) + 1e-9 * np.arange(len(tab_k))
    return float(np.interp(target, d, C_GRID))


def _fill(c, read, pk):
    """Weights for the model run: a contraction that could not be read takes the median weight of the readable ones in
    the POOL_S before it (else of all readable ones, else 0)."""
    out = c.copy()
    for k in np.flatnonzero(~read):
        prev = read & (pk < pk[k]) & (pk >= pk[k] - POOL_S)
        out[k] = float(np.median(c[prev])) if prev.any() else (float(np.median(c[read])) if read.any() else 0.0)
    return out


def solve(depths, target, peaks_s):
    """Cord weights at which the model's fall after each contraction equals `target` (bpm; NaN = not readable, under
    MIN_FALL = no compression). depths(c) gives the model's fall after every contraction for the weights c (None if
    the run failed); it is called once per C_GRID weight for the table, then CORRECT + 1 times on the full set.
    Returns dict(c, ran, capped, depth): the weights (0 for an unreadable contraction), the weights the last run used
    (unreadable contractions filled as _fill does), which falls are deeper than the model reaches, and the model's
    falls in that last run; None if a run failed."""
    target = np.asarray(target, float); pk = np.asarray(peaks_s, float)
    n, read = len(pk), np.isfinite(target)
    tab = []
    for cw in C_GRID:
        d = depths(np.full(n, cw))
        if d is None:
            return None
        tab.append(np.nan_to_num(d, nan=0.0))
    tab = np.array(tab)                                      # (weight, contraction)
    want = read & (target >= MIN_FALL)
    c = np.zeros(n); capped = np.zeros(n, bool)
    for k in np.flatnonzero(want):
        capped[k] = target[k] > tab[-1, k]
        c[k] = C_MAX if capped[k] else _invert(target[k], tab[:, k])
    for _ in range(CORRECT):
        now = depths(_fill(c, read, pk))
        if now is None:
            return None
        for k in np.flatnonzero(want & ~capped & np.isfinite(now)):
            on_table = np.interp(c[k], C_GRID, np.maximum.accumulate(tab[:, k]))
            c[k] = float(np.clip(_invert(on_table + target[k] - now[k], tab[:, k]), 0.0, C_MAX))
    ran = _fill(c, read, pk)
    final = depths(ran)
    if final is None:
        return None
    return dict(c=c, ran=ran, capped=capped, depth=final)


def fit(y, rows, peaks_s, baseline=None, over=None, a=None, sigma=SIGMA):
    """Fit rest, a and a cord weight for every contraction that can be read on the boolean fit `rows` of the FHR bins y
    (2-s bins from time 0, NaN = missing). peaks_s: contraction peaks, s, increasing. baseline: the FHR baseline on the
    same bins (array or one number); by default the centred 10-min rolling median of the fit rows. Only the bins up to
    the last fit row are used and simulated. over: other model parameter values (resting_state). a, sigma: a given
    contraction strength (then it is not read from the recording) and pulse width, e.g. those of a reflex_fit set.

    Returns dict(a, rest, c, target, depth, capped, nb) with one entry per contraction in c (the weight; NaN = not
    fitted), target (measured fall, bpm; NaN = not readable), depth (the model's fall with the fitted weights; NaN
    beyond the fit rows) and capped (fall deeper than the model reaches). None if a model run is non-finite."""
    y = np.asarray(y, float); rows = np.asarray(rows, bool)
    nb = int(np.flatnonzero(rows)[-1]) + 1
    y, rows = y[:nb], rows[:nb]
    pk_all = np.asarray(peaks_s, float)
    if baseline is None:
        base = slow_baseline(np.where(rows, y, np.nan))
    elif np.ndim(baseline) == 0:
        base = np.full(nb, float(baseline))
    else:
        base = np.asarray(baseline, float)[:nb]
    ok = rows & np.isfinite(y) & np.isfinite(base)
    rest = float(np.median(base[ok]))
    target_all = falls(np.where(ok, base - y, np.nan), pk_all)

    sim = np.flatnonzero(pk_all < nb * DT + 4 * sigma)       # contractions whose pressure reaches the fit rows
    pk, tgt = pk_all[sim], target_all[sim]
    n = len(sim)
    read = np.isfinite(tgt)
    out = dict(a=1.0 if a is None else float(a), rest=rest, c=np.full(len(pk_all), np.nan), target=target_all,
               depth=np.full(len(pk_all), np.nan), capped=np.zeros(len(pk_all), bool), nb=nb)
    if not read.any():
        return out

    def depths(a_k, c):
        d = deviation(pk, a_k, c, nb, over, sigma)
        return None if d is None else falls(-d, pk)

    calm = read & (tgt < MIN_FALL)
    if a is not None:
        a = float(a)
    elif calm.sum() >= MIN_CALM:
        gaps = []
        for a_try in A_GRID:
            d0 = depths(float(a_try), np.zeros(n))
            gaps.append(np.inf if d0 is None else abs(np.nanmedian(d0[calm]) - np.median(tgt[calm])))
        a = float(A_GRID[int(np.argmin(gaps))])
    else:
        a = 1.0
    got = solve(lambda c: depths(a, c), tgt, pk)
    if got is None:
        return None
    c, capped, final = got['c'], got['capped'], got['depth']
    out['a'] = a
    out['c'][sim[read]] = c[read]
    out['depth'][sim] = final
    out['capped'][sim] = capped
    return out


def draw(c, rng, k=1):
    """k sets of weights for all contractions, shape (k, len(c)): a fitted contraction (finite c) keeps its weight,
    every other one gets the weight of a fitted contraction picked at random with equal chance (0 if none was fitted).
    rng: numpy Generator."""
    c = np.asarray(c, float)
    have = np.isfinite(c)
    out = np.tile(np.where(have, c, 0.0), (k, 1))
    if have.any() and (~have).any():
        out[:, ~have] = rng.choice(c[have], size=(k, int((~have).sum())))
    return out
