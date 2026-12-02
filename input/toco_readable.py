"""Where the TOCO can show a contraction, so that model and recording are compared only there.

The model makes a deceleration only where its input shows a contraction. Where the TOCO is lost or lies flat (belt
off or slipped, sensor unplugged) the model is given none and stays at rest, while the fetus goes on having
contractions and the measured FHR goes on showing decelerations. A comparison of the two traces over those minutes
(deceleration counts, lowest FHR, time below 110 bpm, FHR spread, share of contractions with a deceleration) counts
every one of them against the model, although no model driven by the TOCO could have made them: it measures the
belt, not the model.

In CTU-UHB (552 recordings, our reading) this is not a detail:
  - the TOCO is lost for 24.6% of the recorded time and flat for a further 0.5%; 0.08% of the 12,553 detected
    contraction peaks lie inside, so almost nothing the model is given is thrown away;
  - towards the end it is worse: of a recording's last 30 minutes the median recording keeps 69%, and 32% of the
    recordings keep less than half;
  - of the measured decelerations that follow no detected contraction, 83% (by duration) sit where the TOCO reads 0
    or is flat; only 17% follow a contraction-sized rise that the detector missed.
  Record 1494 shows it: four decelerations of 32 to 57 bpm within five minutes while the TOCO reads 0.

readable() marks the samples where a contraction could be seen; fair() blanks the others in the measured and in the
model trace alike, before any feature is computed, so that both are judged on the same minutes. With the same fits,
the rank agreement of the clinical features between model and recording rose by 0.02 to 0.08 for every approach we
compared once the comparison was restricted this way; their order did not change.

A sample is unreadable if the TOCO is lost there, or if the raw TOCO varies by less than FLAT_UNITS over the FLAT_S
seconds around it (flat). What counts as lost can be given: the numbers above are for the analyzer pipeline's own
quality flag (lost = qmask_uc > 2), and with it readable() is the mask of that evaluation, sample for sample. Without
it, a raw TOCO that stays at 0 (or is missing) for longer than GAP_S seconds is lost; that needs nothing but the
recording and gives the same answer for 98.1% of the CTU-UHB samples (23.2% unreadable, against 25.1%).
This is on purpose stricter than ctg_signals.uc_valid, which keeps a TOCO of 0 as a reading for fitting: in a
comparison, a stretch that cannot show a contraction must not count.

    from fetosim.input import toco_readable as TR
    keep = TR.readable(toco_4hz)                              # bool per 4 Hz sample; or readable(toco_4hz, qmask_uc > 2)
    measured, model = TR.fair(keep, fhr_measured_4hz, fhr_model_4hz)      # NaN where the TOCO is unreadable
    TR.shares(toco_4hz)                                       # how much of the recording that is
"""
import numpy as np
import pandas as pd

FS = 4                  # Hz: sampling rate of the raw TOCO
GAP_S = 30.0            # s: a raw TOCO at 0 (or missing) for longer than this is lost; shorter gaps are bridged
FLAT_UNITS = 3.0        # TOCO units: a smaller range over FLAT_S is a flat line
FLAT_S = 180.0          # s: the stretch around a sample over which the range is taken
LAST_MIN = 30           # minutes: shares() also reports the end of the recording, where the features are read


def lost(toco, fs=FS):
    """Samples in a stretch where the raw TOCO holds no reading (0 or not finite) for longer than GAP_S seconds."""
    toco = np.asarray(toco, float)
    none = ~np.isfinite(toco) | (toco == 0)
    edge = np.diff(np.r_[0, none.astype(np.int8), 0])
    out = np.zeros(len(toco), bool)
    for a, b in zip(np.flatnonzero(edge == 1), np.flatnonzero(edge == -1)):
        if (b - a) / fs > GAP_S:
            out[a:b] = True
    return out


def readable(toco, lost_mask=None, fs=FS):
    """True for the samples of the raw TOCO (sampled at fs Hz) where a contraction could be seen: the TOCO is not
    lost (lost_mask: bool per sample, e.g. the pipeline's qmask_uc > 2; default lost(toco)) and not a flat line (its
    range over the FLAT_S seconds centred on the sample is at least FLAT_UNITS; missing samples are left out of the
    range, zeros are part of it)."""
    toco = np.asarray(toco, float)
    gone = lost(toco, fs) if lost_mask is None else np.asarray(lost_mask, bool)[:len(toco)]
    win = int(FLAT_S * fs) | 1
    s = pd.Series(toco)
    span = (s.rolling(win, center=True, min_periods=1).max() - s.rolling(win, center=True, min_periods=1).min()).to_numpy()
    return ~gone & (span >= FLAT_UNITS)


def fair(keep, *traces):
    """Copies of the traces (same sampling as keep) with NaN where keep is false: the measured and the model FHR, so
    that every feature is computed on the same samples of both. A trace longer than keep is cut to its length."""
    keep = np.asarray(keep, bool)
    return tuple(np.where(keep, np.asarray(x, float)[:len(keep)], np.nan) for x in traces)


def shares(toco, lost_mask=None, fs=FS):
    """How much of a recording's TOCO cannot show a contraction: dict(lost, flat, unreadable) as shares of all
    samples (flat: not lost, but the line is flat), and last (the unreadable share of the last LAST_MIN whole
    minutes; NaN if the recording is shorter). lost_mask as in readable()."""
    toco = np.asarray(toco, float)
    gone = lost(toco, fs) if lost_mask is None else np.asarray(lost_mask, bool)[:len(toco)]
    keep = readable(toco, gone, fs)
    per_min = int(60 * fs)
    n_min = len(toco) // per_min
    last = float(1.0 - keep[(n_min - LAST_MIN) * per_min:n_min * per_min].mean()) if n_min >= LAST_MIN else float('nan')
    return dict(lost=float(gone.mean()), flat=float((~gone & ~keep).mean()), unreadable=float(1.0 - keep.mean()), last=last)
