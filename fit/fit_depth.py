"""Fit the model to one CTG window by timing and depth instead of squared error (which flattens the model).

With the reflex gain g = 1:
  lag   shift of the pressure pulses against the TOCO peaks (5-s grid) that best correlates the model FHR with the
        measured FHR after its slow baseline is removed;
  a     contraction strength, by bisection, so that the model's dips are as deep as the measured ones (5th percentile
        of the deviation from rest on the fit rows);
  w_um  cord compression on (1) or off (0), whichever correlates better;
  b     baseline, closed form (fit_window.observe): the model's mean matches the measured one on the fit rows.

    from fetosim.fit import fit_depth as FD
    res = FD.fit(fhr_bins, train_rows, peaks_s)      # dict: a, w_um, g, lag, corr_train
"""
import numpy as np
import pandas as pd

from fetosim.fit.fit_window import A_BOUNDS, simulate
from fetosim.input.ctg_signals import DT
from fetosim.input.toco_to_pressure import pulses, time_grid
from fetosim.model.simulate import P_CON

LAGS = np.arange(-150.0, 60.0 + 1, 5.0)     # s; negative = the pressure pulse comes before the TOCO peak
SLOW_S = 600                                # slow baseline: centred rolling median over this many seconds
DEPTH_PCT = 5                               # dips are compared at this percentile of the deviation from rest
BISECTIONS = 17                             # a to about 1e-5


def remove_slow_baseline(y: np.ndarray) -> np.ndarray:
    """Measured FHR bins minus their centred 10-min rolling median (NaN where FHR is missing)."""
    return y - pd.Series(y).rolling(SLOW_S // DT, center=True, min_periods=1).median().to_numpy()


def corr(x: np.ndarray, f: np.ndarray, rows: np.ndarray) -> float:
    """Pearson correlation of x and f on `rows` where both are finite; NaN if undefined."""
    m = rows & np.isfinite(x) & np.isfinite(f)
    if m.sum() < 3 or np.std(x[m]) == 0 or np.std(f[m]) == 0:
        return float('nan')
    return float(np.corrcoef(x[m], f[m])[0, 1])


def fit(y: np.ndarray, rows: np.ndarray, peaks_s) -> dict:
    """Fit lag, a and w_um (g = 1) to FHR bins y on the boolean `rows`. Only the bins up to the last fit row are
    simulated. Returns dict(a, w_um, g, lag, corr_train)."""
    nb = int(np.flatnonzero(rows)[-1]) + 1
    y, rows = y[:nb], rows[:nb]
    tg = time_grid(nb); pk = np.asarray(peaks_s, float)
    yd = remove_slow_baseline(y)
    target = float(np.percentile(yd[rows & np.isfinite(yd)], DEPTH_PCT))     # negative: how deep the measured dips go

    def model(a, w, lag):
        f = simulate(pulses(pk + lag, tg, a * P_CON), w, 1.0, nb)
        return None if f is None else f - f[0]

    def depth(a, w, lag):
        f = model(a, w, lag)
        return -np.inf if f is None else float(np.percentile(f[rows], DEPTH_PCT))

    best = None
    for w in (0.0, 1.0):
        cs = [corr(yd, f, rows) if (f := model(1.0, w, lag)) is not None else np.nan for lag in LAGS]
        lag = float(LAGS[int(np.nanargmax(cs))]) if np.isfinite(cs).any() else 0.0
        lo, hi = A_BOUNDS
        if depth(hi, w, lag) > target:            # even the strongest contraction is too shallow
            a = hi
        elif depth(lo, w, lag) < target:          # even the weakest is too deep
            a = lo
        else:
            for _ in range(BISECTIONS):
                a = 0.5 * (lo + hi)
                lo, hi = (lo, a) if depth(a, w, lag) < target else (a, hi)
            a = 0.5 * (lo + hi)
        f = model(a, w, lag)
        c = corr(yd, f, rows) if f is not None else float('nan')
        if best is None or (np.isfinite(c) and not c <= best['corr_train']):
            best = dict(a=float(a), w_um=w, g=1.0, lag=lag, corr_train=c)
    return best
