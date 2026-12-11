#!/usr/bin/env python3
"""Build the Fetosim CTG Viewer: measured against model FHR for every CTU-UHB recording.

usage: python examples/ctg_viewer/build.py [--pipeline DIR] [--headers DIR] [--out DIR] [--records ID ...]
                                           [--jobs N]

  --pipeline DIR   the CTG preprocessing / analyzer pipeline checkout (default ../ctg-preprocessing-pipeline-main,
                   next to this repo). Read from it: ctg_annotate.py (baseline, events, contractions),
                   data/01_raw/data_raw.mat (4 Hz FHR and TOCO), data/02_interim/data_prepped.mat (quality masks)
                   and site/data/rec_<id>.json (its cached contraction detections, for the records it has scored).
  --headers DIR    folder with the CTU-UHB .hea files, for pH, Apgar, gestation and the second-stage position
                   (default data/ctu-chb-intrapartum-cardiotocography-database-1.0.0 in this repo)
  --out DIR        output folder (default outputs/ctg_viewer in this repo)
  --records ID     build only these records (default: all 552)
  --jobs N         worker processes (default: all cores)

Writes index.html, records.json, traces.txt, base.txt, mhr.txt, events.json and inter_<id>.json into --out.
The page loads its data with fetch, so serve the folder:  python -m http.server -d outputs/ctg_viewer

Per record: clean the 4 Hz FHR, bin FHR and TOCO to 2 s, cut the empty start and end, take baseline, events,
contractions and quality masks from the analyzer pipeline, fit the model on the first 20 minutes, and run it with
the fitted and with the published parameters (FHR, its baseline and decelerations, maternal heart rate and, for the
depth-fitted records, the intermediate signals). Records that pass the page's quality and coupling filters (plus
DEPTH_EXTRA) get the timing-and-depth fit of fit/fit_depth.py; the others the squared-error fit of
fit/fit_window.py.
"""
import sys

if '--help' in sys.argv or '-h' in sys.argv:
    print(__doc__)
    sys.exit(0)

import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

ap = argparse.ArgumentParser(add_help=False)
ap.add_argument('--pipeline', type=Path, default=REPO.parent / 'ctg-preprocessing-pipeline-main')
ap.add_argument('--headers', type=Path, default=REPO / 'data/ctu-chb-intrapartum-cardiotocography-database-1.0.0')
ap.add_argument('--out', type=Path, default=REPO / 'outputs/ctg_viewer')
ap.add_argument('--records', nargs='*')
ap.add_argument('--jobs', type=int, default=None)
ARGS = ap.parse_args()

RAW_MAT = ARGS.pipeline / 'data/01_raw/data_raw.mat'
PREPPED = ARGS.pipeline / 'data/02_interim/data_prepped.mat'
CACHE = ARGS.pipeline / 'site/data'
for path in (ARGS.pipeline / 'ctg_annotate.py', RAW_MAT, PREPPED, ARGS.headers, HERE / 'index.html'):
    if not path.exists():
        sys.exit(f'error: {path} not found')
if ARGS.jobs is not None and ARGS.jobs < 1:
    sys.exit('error: --jobs must be at least 1')

import base64  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import multiprocessing as mp  # noqa: E402
import shutil  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402
import scipy.io  # noqa: E402
from scipy.signal import medfilt  # noqa: E402

sys.path.insert(0, str(REPO.parent))            # folder holding fetosim/
sys.path.insert(0, str(ARGS.pipeline))          # ctg_annotate.py
import ctg_annotate as CA  # noqa: E402

from fetosim.fit import fit_depth as FD  # noqa: E402
from fetosim.fit import fit_window as FW  # noqa: E402
from fetosim.fit import model_events as ME  # noqa: E402
from fetosim.input import ctg_signals as CS  # noqa: E402
from fetosim.input.toco_to_pressure import PEAK, SIGMA, detect_peaks, pulses, time_grid  # noqa: E402
from fetosim.model import simulate as S  # noqa: E402

DT, FS, SPB = CS.DT, CS.FS, CS.DT * CS.FS       # 2-s bins, 4 Hz, 8 samples per bin
TRAIN = CS.TRAIN                                # fit window: the first 600 bins (20 min) after trimming
MIN_TRAIN_ROWS = 30                             # 60 s of usable signal
MAX_FLAGGED, MIN_COUPLED, NEAR_S = 0.10, 0.5, 30    # the page's default filters; decel within 30 s of a contraction
DEPTH_EXTRA = {'1345', '1349', '1429'}          # depth-fitted although they fail the default filters
MISSING = -32768                                # int16 packing: value x 100, MISSING = no value
INTER = ['q_uta', 'q_uma', 'po2_a', 'ptm_a', 'r_c', 'r_b', 'e_v', 'e_s', 'z_tv', 'z_ts']
HEADER = dict(ph='pH', bdecf='BDecf', apgar1='Apgar1', apgar5='Apgar5', weeks='Gest. weeks',
              stage2_min='II.stage', deliv='Deliv. type', pos2='Pos. II.st.')

RAW = None                                      # data_raw.mat records, loaded once and shared with the workers


def read_header(rid: str) -> dict:
    """Clinical fields of one record from its .hea file; missing or NaN values become None."""
    out = dict.fromkeys(HEADER)
    path = ARGS.headers / f'{rid}.hea'
    if not path.is_file():
        return out
    for line in path.read_text().splitlines():
        for key, label in HEADER.items():
            if line.startswith('#' + label):
                try:
                    v = float(line[len(label) + 1:].split()[0])
                except (ValueError, IndexError):
                    continue
                out[key] = v if math.isfinite(v) else None
    return out


def cached_contractions(rid: str, total_min: float) -> list:
    """Onset and offset (s from the start of the untrimmed record) of each contraction in the pipeline's site
    export, which stores them as minutes before the end of the record."""
    events = json.loads((CACHE / f'rec_{rid}.json').read_text()).get('events', [])
    return [((e['a'] + total_min) * 60, (e['b'] + total_min) * 60) for e in events if e['k'] == 'contraction']


def pack(arrays) -> str:
    """Series of floats (NaN = missing) -> base64 of gzip of little-endian int16 (value x 100)."""
    x = np.concatenate(arrays)
    q = np.where(np.isfinite(x), np.clip(np.round(x * 100), -32767, 32767), MISSING).astype('<i2')
    return base64.b64encode(gzip.compress(q.tobytes(), 9, mtime=0)).decode()


def at_bin_ends(x4: np.ndarray, i0: int, n: int) -> np.ndarray:
    """A 4 Hz series sampled at the end of each of n 2-s bins that start at sample i0 (NaN past the end)."""
    idx = i0 + SPB * (np.arange(n) + 1)
    out = np.full(n, np.nan)
    ok = idx < len(x4)
    out[ok] = x4[idx[ok]]
    return out


def event_list(events, shift_s: float, total_s: float) -> list:
    """Event table -> [[onset s, offset s, type], ...] on the trimmed time axis."""
    out = []
    for e in events.itertuples():
        on, off = e.onset_sec - shift_s, e.offset_sec - shift_s
        if off > 0 and on < total_s:
            out.append([round(max(on, 0.0), 1), round(min(off, total_s), 1), e.display_type])
    return out


def model_run(peaks_s, a: float, w: float, g: float, lag: float, n: int, shift_for, qmask) -> dict:
    """Run the model on the pulse input and return everything the page shows for one parameter set: FHR bins shifted
    to the measured baseline (shift_for(f) -> b), its FIGO baseline (estimated under the measured FHR's quality mask
    `qmask`, so both baselines see the same stretches), its decelerations, maternal HR and the intermediate signals.
    None if the run is non-finite."""
    pk = np.asarray(peaks_s, float) + lag
    put = pulses(pk, time_grid(n), a * S.P_CON)
    o, _, ok = S.run(put, w_um=w, g=g)
    per = int(round(DT / (S.DTS * S.OE)))                    # model outputs per 2-s bin
    f = o['fhr'][:n * per].reshape(n, per).mean(1)
    if not ok or not np.isfinite(f).all():
        return None
    b = shift_for(f)
    shift = b - f[0]
    f4 = np.interp(np.arange(n * SPB) / FS, (np.arange(n) + 1) * DT, f + shift)     # the binned trace, at 4 Hz
    base = CA.estimate_fhr_baseline(f4, qmask, FS)
    ev = ME.detect(f4, b, FS)
    if len(ev):
        links = CA.link_fhr_uc_events(ev, ME.pulse_contractions(pk, SIGMA, a * S.P_CON))
        ev['display_type'] = [CA._decel_display_type(t, s) for t, s in zip(ev.event_type, links.soft_label)]
    om, _, okm = S.run(put, w_um=w, g=g, mhr=2, vaso=1, autotx=1)
    mh = om['mhr'][:n * per].reshape(n, per).mean(1) if okm else np.full(n, np.nan)
    inter = {k: o[k][:n * per].reshape(n, per).mean(1) * (60 if k.startswith('q_') else 1) for k in INTER}
    return dict(f=f + shift, b=b, base=base[np.minimum(SPB * (np.arange(n) + 1), len(base) - 1)],
                events=event_list(ev, 0, n * DT), mhr=mh,
                inter={k: [float(f'{v:.4g}') for v in x] for k, x in inter.items()})


def build_record(job) -> dict:
    """Everything for one record. job = (index into RAW, record id, whether the pipeline has processed it)."""
    idx, rid, cached = job
    warnings.filterwarnings('ignore')
    d = RAW[idx]
    fhr4, uc4 = np.asarray(d.fhr, float), np.asarray(d.uc, float)
    y, u = CS.bin_fhr(CS.clean_fhr(fhr4), np.c_[fhr4, uc4], uc_zero_valid=True)
    some = np.flatnonzero(np.isfinite(y) | np.isfinite(u))
    if not len(some):
        return None
    k0, n = int(some[0]), int(some[-1] - some[0] + 1)        # time 0 = first bin with FHR or TOCO
    y, u = y[k0:k0 + n], u[k0:k0 + n]
    i0, trim, total = k0 * SPB, k0 * DT, n * DT
    nan = np.full(n, np.nan)

    sub = CA.load_subject(PREPPED, idx + 1)
    ann = CA.annotate_subject(sub['fhr'], sub['uc'], sub['qmask_fhr'], sub['qmask_uc'])
    flagged = lambda q: round(float(np.mean(q[i0:i0 + n * SPB] != 0)), 4)
    hdr = read_header(rid)
    rec = dict(id=rid, n=n, trim=trim, ph=hdr['ph'], bdecf=hdr['bdecf'], apgar1=hdr['apgar1'], apgar5=hdr['apgar5'],
               weeks=hdr['weeks'], stage2_min=hdr['stage2_min'], deliv=hdr['deliv'],
               stage2=hdr['pos2'] - i0 if hdr['pos2'] and hdr['pos2'] > 0 else -1.0,
               mf=flagged(sub['qmask_fhr']), mu=flagged(sub['qmask_uc']), fw=round(min(TRAIN, n) * DT / 60, 2))
    measured = event_list(ann['events'], trim, total)
    decels = [e for e in measured if e[2] != 'acceleration']
    rec['nd'] = len(decels)

    # contractions: the pipeline's cached detections where it has scored the record, else this repo's peak detector
    if cached:
        filled, _ = CS.carry_uc(u)
        sm = medfilt(np.nan_to_num(filled, nan=np.nanmedian(u) if np.isfinite(u).any() else 0.0), PEAK['medfilt'])
        spans, peaks = [], []
        for on, off in cached_contractions(rid, len(fhr4) / FS / 60):
            on, off = on - trim, off - trim
            lo, hi = max(0, math.ceil(on / DT) - 1), min(n - 1, math.floor(off / DT) - 1)
            if hi < lo:
                continue
            spans.append([round(on), round(off)])
            peaks.append(int(lo + np.argmax(sm[lo:hi + 1]) + 1) * DT)      # highest TOCO bin of the contraction
        rec.update(src='pipeline', spans=spans, peaks=peaks)
        near = [any(e[0] <= s[1] + NEAR_S and e[1] >= s[0] - NEAR_S for e in decels) for s in spans]
        rec['cd'] = round(float(np.mean(near)), 4) if spans else None
    else:
        rec.update(src='fetosim', peaks=[int(p) for p in detect_peaks(u)] if np.isfinite(u).any() else [], cd=None)
    peaks = rec['peaks']
    rec['cr'] = round(len(peaks) / (total / 600), 3)

    series = dict(y=y, u=u, fit=nan, pub=nan, base=[at_bin_ends(ann['baseline'], i0, n), nan, nan], mhr=[nan, nan])
    out = dict(rec=rec, series=series, events=dict(m=measured), inter=None)

    rows = CS.valid_rows(y, u)[0]
    tr = rows.copy(); tr[TRAIN:] = False
    te = rows.copy(); te[:TRAIN] = False
    if tr.sum() < MIN_TRAIN_ROWS:
        rec['error'] = 'fewer than 60 s of usable signal in the first 20 min'
        return out
    rmse = lambda p, m: float(np.sqrt(np.mean((y[m] - p[m]) ** 2))) if m.any() else None
    baseline_b = lambda f: FW.observe(f, y, tr)[2]

    depth = rid in DEPTH_EXTRA or (rec['mf'] <= MAX_FLAGGED and rec['mu'] <= MAX_FLAGGED
                                   and rec['cd'] is not None and rec['cd'] >= MIN_COUPLED)
    if depth:
        th = FD.fit(y, tr, peaks)
    else:
        nw = min(TRAIN, n)
        th = dict(FW.fit_pulses(y[:nw], tr[:nw], np.asarray(peaks, float)), lag=0.0)
    qmask = np.zeros(n * SPB, np.uint8)
    q = sub['qmask_fhr'][i0:i0 + n * SPB]
    qmask[:len(q)] = q
    fit = model_run(peaks, th['a'], th['w_um'], th['g'], th['lag'], n, baseline_b, qmask)
    pub = model_run(peaks, 1.0, 1.0, 1.0, 0.0, n, baseline_b, qmask)
    if fit is None or pub is None:
        rec['error'] = 'the model run became non-finite'
        return out
    rec.update(a=th['a'], w=th['w_um'], g=th['g'], b=fit['b'], rmse_train=rmse(fit['f'], tr),
               rmse_test=rmse(fit['f'], te), b0=pub['b'], rmse0_train=rmse(pub['f'], tr), rmse0_test=rmse(pub['f'], te))
    if depth:
        yd = FD.remove_slow_baseline(y)
        r3 = lambda c: round(c, 3) if math.isfinite(c) else None
        rec.update(lag=th['lag'], method='depth', inter=True, corr_train=r3(FD.corr(yd, fit['f'], tr)),
                   corr_test=r3(FD.corr(yd, fit['f'], te)))
        out['inter'] = dict(fit=fit['inter'], **{'def': pub['inter']})
    series.update(fit=fit['f'], pub=pub['f'], mhr=[fit['mhr'], pub['mhr']])
    series['base'][1:] = [fit['base'], pub['base']]
    out['events'].update(f=fit['events'], p=pub['events'])
    return out


def main():
    global RAW
    RAW = scipy.io.loadmat(str(RAW_MAT), squeeze_me=True, struct_as_record=False)['data']
    ids = [str(int(d.record_id)) for d in RAW]
    cached = {p.stem.rsplit('_', 1)[1] for p in CACHE.glob('rec_*.json')}
    want = set(ARGS.records) if ARGS.records else set(ids)
    if want - set(ids):
        sys.exit(f"error: unknown record(s): {', '.join(sorted(want - set(ids)))}")
    jobs = [(i, rid, rid in cached) for i, rid in enumerate(ids) if rid in want]
    S.steady(); S.lib()                              # compile the core and find rest once, before forking

    results = []
    with mp.get_context('fork').Pool(ARGS.jobs) as pool:
        for k, res in enumerate(pool.imap(build_record, jobs), 1):
            if res is not None:
                results.append(res)
            if sys.stderr.isatty():
                print(f'\r{k}/{len(jobs)} records', end='\n' if k == len(jobs) else '', file=sys.stderr, flush=True)
    if not results:
        sys.exit('error: no record has any signal')

    out = ARGS.out
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob('inter_*.json'):
        old.unlink()
    off = 0
    for res in results:
        res['rec']['off'] = off
        off += 4 * res['rec']['n']
        if res['inter']:
            (out / f"inter_{res['rec']['id']}.json").write_text(json.dumps(res['inter'], separators=(',', ':')))
    ser = [r['series'] for r in results]
    (out / 'traces.txt').write_text(pack([x for s in ser for x in (s['y'], s['u'], s['fit'], s['pub'])]))
    (out / 'base.txt').write_text(pack([x for s in ser for x in s['base']]))
    (out / 'mhr.txt').write_text(pack([x for s in ser for x in s['mhr']]))
    (out / 'records.json').write_text(json.dumps([r['rec'] for r in results], separators=(',', ':')))
    (out / 'events.json').write_text(json.dumps({r['rec']['id']: r['events'] for r in results}, separators=(',', ':')))
    shutil.copyfile(HERE / 'index.html', out / 'index.html')
    n_err = sum('error' in r['rec'] for r in results)
    n_depth = sum(r['rec'].get('method') == 'depth' for r in results)
    print(f'{len(results)} records ({n_depth} depth-fitted, {n_err} without a model trace) -> {out}')
    print(f'view: python -m http.server -d {out}')


if __name__ == '__main__':
    main()
