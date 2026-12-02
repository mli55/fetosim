"""The deceleration after each contraction as five numbers, read the same way on a recording and on the model.

Squared error on the trace punishes a deceleration that is a few seconds off twice, and rewards a model that stays
flat. The reflex values (reflex_fit) are therefore judged on what a deceleration looks like. Each contraction owns the
window from 30 s before its peak to 120 s after it (cut 15 s before the next peak; fit_cord.windows). In that window,
on dev = baseline - FHR (positive in a deceleration):

  depth   the largest fall below the baseline, bpm
  delay   the lowest point minus the contraction's peak, s
  length  seconds the FHR stays VISIBLE bpm or more below the baseline around the lowest point (0: no visible fall)
  fall    from where the FHR passes VISIBLE bpm below the baseline to the lowest point, s
  rise    from the lowest point back to VISIBLE bpm below the baseline, s

A recording is read on a SMOOTH_S-s moving average of its 4 Hz FHR against a baseline (measured). Beat-to-beat
variability shortens a deceleration read that way, so a clean model trace read as it is looks longer than the same
deceleration would in a recording: the published model's 35 bpm deceleration is 112 s long as it is and reads as
77 s with the variability of CTU-UHB recordings added. as_recorded reads the model like with like: resampled to
4 Hz, stretches of measured variability added (calm_blocks cuts them from a recording), the same moving average.

    from fetosim.fit import decel_shape as DS
    meas = DS.measured(fhr_4hz, baseline_4hz, peaks_s)          # DataFrame, one row per contraction
    mod = DS.read(o['t'], o['fhr'][0] - o['fhr'], peaks_s)      # the model as it is (o: fit_cord.run)
    blocks = DS.calm_blocks(fhr_4hz, baseline_4hz)
    mod = DS.as_recorded(o['t'], o['fhr'], o['fhr'][0], peaks_s, blocks, np.random.default_rng(0))
"""
import warnings

import numpy as np
import pandas as pd

from fetosim.fit.fit_cord import windows

FS = 4                          # Hz: sampling rate of a recording
VISIBLE = 5.0                   # bpm below the baseline: a deceleration lasts while the FHR stays at or beyond this
SMOOTH_S = 5.0                  # s: moving average a recording is read on
MIN_SEEN = 0.5                  # share of a window that must be readable
MIN_BPM = 30.0                  # a lower FHR value is a recording artefact
BLOCK_S = 60.0                  # s: length of a stretch of variability
EVENT_BPM = 15.0                # bpm from the baseline: a deceleration or acceleration (calm_blocks keeps clear of them)
MARGIN_S = 15.0                 # s kept clear on either side of one
COLS = ['depth', 'delay', 'length', 'fall', 'rise', 'seen']


def read(t, dev, peaks_s, ok=None):
    """Depth, delay, length, fall and rise after each contraction (peaks_s: peaks in s on t's clock) from dev =
    baseline - FHR at the evenly spaced times t (s). ok: readable samples (default: where dev is finite). Returns a
    DataFrame with one row per contraction and the columns COLS; `seen` is the readable share of the window. A window
    under MIN_SEEN readable has no numbers; a fall under VISIBLE has a depth, a delay and length 0."""
    t, dev = np.asarray(t, float), np.asarray(dev, float)
    ok = np.isfinite(dev) if ok is None else np.asarray(ok, bool)
    pk = np.asarray(peaks_s, float)
    dt = t[1] - t[0]
    out = np.full((len(pk), len(COLS)), np.nan)
    for k, (lo, hi) in enumerate(windows(pk)):
        i0, i1 = np.searchsorted(t, [lo, hi])
        if i1 - i0 < 4:
            continue
        seen = ok[i0:i1]
        out[k, 5] = seen.mean()
        if out[k, 5] < MIN_SEEN:
            continue
        d = np.where(seen, dev[i0:i1], np.nan)
        n = int(np.nanargmax(d))
        out[k, 0], out[k, 1] = max(float(d[n]), 0.0), t[i0 + n] - pk[k]
        if d[n] < VISIBLE:
            out[k, 2] = 0.0
            continue
        below = np.nan_to_num(d, nan=VISIBLE) >= VISIBLE          # a gap inside the deceleration does not end it
        a = n
        while a > 0 and below[a - 1]:
            a -= 1
        b = n
        while b < len(d) - 1 and below[b + 1]:
            b += 1
        out[k, 2:5] = (b - a + 1) * dt, (n - a) * dt, (b - n) * dt
    return pd.DataFrame(out, columns=COLS)


def smooth(x, fs=FS):
    """Centred SMOOTH_S-s moving average of a trace sampled at fs Hz (missing samples ignored)."""
    win = int(round(SMOOTH_S * fs)) | 1
    return pd.Series(x).rolling(win, center=True, min_periods=1).mean().to_numpy()


def measured(fhr, baseline, peaks_s, fs=FS):
    """read() on a recording: fhr (bpm at fs Hz from time 0, NaN = missing) as its SMOOTH_S-s moving average against
    `baseline` (array on the same samples, or one number)."""
    fhr = np.asarray(fhr, float)
    base = np.broadcast_to(np.asarray(baseline, float), fhr.shape)
    ok = np.isfinite(fhr) & (fhr > MIN_BPM) & np.isfinite(base)
    sm = smooth(np.where(ok, fhr, np.nan), fs)
    return read(np.arange(len(fhr)) / fs, base - sm, peaks_s, ok & np.isfinite(sm))


def calm_blocks(fhr, baseline, fs=FS):
    """Stretches of a recording's own beat-to-beat variability: FHR minus baseline in whole BLOCK_S-s blocks with no
    missing sample and no deceleration or acceleration (the moving average EVENT_BPM or more from the baseline) within
    MARGIN_S s; each block's mean is removed. Returns an array (blocks, samples), possibly with no rows.
    A stand-in for blocks cut around the events of a deceleration detector, which our fits used: on CTU-UHB these
    blocks vary a little less (3.0 against 3.6 bpm after the moving average)."""
    fhr = np.asarray(fhr, float)
    base = np.broadcast_to(np.asarray(baseline, float), fhr.shape)
    r = fhr - base
    ok = np.isfinite(r) & (fhr > MIN_BPM)
    event = np.abs(np.nan_to_num(smooth(np.where(ok, r, np.nan), fs))) >= EVENT_BPM
    m = int(MARGIN_S * fs)
    ok &= pd.Series(event).rolling(2 * m + 1, center=True, min_periods=1).max().to_numpy() < 0.5
    L = int(BLOCK_S * fs)
    edge = np.diff(np.r_[0, ok.astype(np.int8), 0])
    blocks = []
    for a, b in zip(np.flatnonzero(edge == 1), np.flatnonzero(edge == -1)):
        for k in range((b - a) // L):
            x = r[a + k * L:a + (k + 1) * L]
            blocks.append(x - x.mean())
    return np.array(blocks) if blocks else np.zeros((0, L))


def variability(blocks, n, rng):
    """n samples of variability: random blocks joined end to end, each shifted to start where the last one ended (no
    jump at the joins); the mean is removed. rng: numpy Generator."""
    out, level = [], 0.0
    for b in blocks[rng.integers(0, len(blocks), size=n // blocks.shape[1] + 1)]:
        out.append(b - b[0] + level)
        level = out[-1][-1]
    x = np.concatenate(out)[:n]
    return x - x.mean()


def as_recorded(t, fhr, rest, peaks_s, blocks, rng, draws=6, fs=FS):
    """read() on a model trace (fhr at times t, any even step) read as a recording is: resampled to fs Hz, variability
    from `blocks` added, the SMOOTH_S-s moving average, against the resting rate `rest`. The median over `draws`
    draws of the variability."""
    t4 = np.arange(t[0], t[-1], 1.0 / fs)
    f4 = np.interp(t4, t, fhr)
    got = [read(t4, rest - smooth(f4 + variability(blocks, len(f4), rng), fs), peaks_s, np.ones(len(t4), bool)).to_numpy()
           for _ in range(draws)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)             # a contraction with no number in any draw
        return pd.DataFrame(np.nanmedian(np.array(got), axis=0), columns=COLS)
