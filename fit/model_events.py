"""Decelerations in a generated (model) FHR trace.

Same definitions as the analyzer pipeline's detector (at least 15 bpm below rest for at least 15 s; prolonged beyond
3 min), but measured against the model's known resting rate and without smoothing, signal-quality or signal-loss
handling: a generated trace is noiseless and has no gaps. Each distinct dip is its own deceleration, even when the
rate has not returned to rest between two contractions.

    from fetosim.fit import model_events as ME
    ev = ME.detect(fhr_4hz, rest_bpm)          # DataFrame in the pipeline's event-table layout
"""
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

DEPTH = 15.0            # bpm below rest
MIN_S = 15.0            # s at or beyond DEPTH
PROLONGED_S = 180.0     # s; longer events are prolonged decelerations
HYS = 0.5               # an event extends while the dip stays beyond HYS * DEPTH
DIP_PROMINENCE = 5.0    # bpm: two dips are distinct if the rate recovers by this much between them

COLUMNS = ['event_id', 'event_type', 'onset_sec', 'offset_sec', 'nadir_or_peak_sec', 'duration_sec',
           'onset_to_nadir_sec', 'depth_or_height_bpm', 'area_bpm_sec']


def detect(fhr: np.ndarray, rest: float, fs: float = 4.0) -> pd.DataFrame:
    """Decelerations of `fhr` (bpm, sampled at fs Hz) below the resting rate `rest`. Returns one row per event with
    the columns the pipeline's linker (link_fhr_uc_events) reads."""
    dev = rest - np.asarray(fhr, float)
    out = np.r_[False, dev >= HYS * DEPTH, False]
    starts, ends = np.flatnonzero(out[1:] & ~out[:-1]), np.flatnonzero(~out[1:] & out[:-1])   # run = [s, e)
    rows = []
    for s, e in zip(starts, ends):
        seg = dev[s:e]
        pk, _ = find_peaks(np.r_[0.0, seg, 0.0], height=DEPTH, prominence=DIP_PROMINENCE)
        pk = pk - 1
        cuts = [0] + [int(a + np.argmin(seg[a:b + 1])) for a, b in zip(pk[:-1], pk[1:])] + [len(seg)]
        for a, b in zip(cuts[:-1], cuts[1:]):
            part = seg[a:b]
            if (part >= DEPTH).sum() / fs < MIN_S:
                continue
            i0, i1, nad = s + a, min(s + b, len(dev) - 1), s + a + int(np.argmax(part))    # i1: first sample after
            dur = (i1 - i0) / fs
            rows.append(dict(event_type='prolonged_deceleration' if dur > PROLONGED_S else 'deceleration',
                             onset_sec=i0 / fs, offset_sec=i1 / fs, nadir_or_peak_sec=nad / fs, duration_sec=dur,
                             onset_to_nadir_sec=(nad - i0) / fs, depth_or_height_bpm=float(part.max()),
                             area_bpm_sec=float(part.sum() / fs)))
    if not rows:
        return pd.DataFrame(columns=COLUMNS)
    df = pd.DataFrame(rows)
    df.insert(0, 'event_id', np.arange(1, len(df) + 1))
    return df


def pulse_contractions(peaks_s, sigma: float, height: float) -> pd.DataFrame:
    """The model's own input as a contraction table for the linker: one contraction per Gaussian pressure pulse,
    onset and offset at 2 sigma either side of the peak."""
    pk = np.asarray(peaks_s, float)
    return pd.DataFrame(dict(contraction_id=np.arange(1, len(pk) + 1), onset_sec=pk - 2 * sigma, peak_sec=pk,
                             offset_sec=pk + 2 * sigma, area_above_baseline=height * sigma * np.sqrt(2 * np.pi),
                             peak_amp_rel=float(height)))
