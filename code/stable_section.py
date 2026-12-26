# -*- coding: utf-8 -*-
"""
Stable drilling section identification and hole-level responses.

Author: Jingqi Cui

Automatic part of the procedure described in Section 2 of the article (parameters in Table 4):
  1. restrict the record to the drilling window (bit advancing and rotary speed within the set range);
  2. standardise WOB and torque and segment them jointly (shared breakpoints) with PELT using
     an RBF cost (ruptures);
  3. mark a sample as stable when the rolling standard deviation of every channel is below a
     threshold, and a segment as stable when the share of stable samples exceeds a ratio;
     raise the threshold step by step if too little of the record is stable;
  4. exclude the initial drilling section and the stopping section, merge adjacent stable
     segments unless a step change separates them, and drop sections shorter than a minimum length.
In the article, the automatic result was then checked against the raw waveforms by hand.

Lengths (segment size, window, search ranges) are given in millimetres of penetration and
converted to samples with the set ROP. Signals are sampled at 10 Hz.

Requires numpy, pandas and ruptures.
"""
import numpy as np
import pandas as pd
import ruptures as rpt

FS = 10.0                      # sampling frequency, Hz
BIT_DIAMETER_MM = 60.0

# Parameters listed in Table 4 of the article; init_stop and step_thr are additional settings of the code
DEFAULTS = dict(
    pen=5.0,          # PELT penalty
    min_mm=1.0,       # minimum PELT segment length, mm
    win_mm=2.0,       # rolling standard deviation window, mm
    thr=0.15,         # initial threshold of the standardised rolling standard deviation
    ratio=0.8,        # a segment is stable when the share of stable samples exceeds this value
    target=0.6,       # adaptive threshold: raise thr while the stable share of the window is below target
    step=0.05,        # adaptive threshold increment
    max_iter=10,      # maximum number of increments
    init_mm=10.0,     # search range of the initial drilling section, from the window start, mm
    init_stop=0.95,   # the initial section search stops at a segment whose stable share reaches this value
    end_mm=5.0,       # search range of the stopping section, back from the window end, mm
    step_thr=1.0,     # step change between adjacent stable segments (Cohen's d)
    keep_mm=3.0,      # minimum length of a retained stable section, mm
)


def _interp_nan(y):
    y = np.asarray(y, float).copy()
    ok = np.isfinite(y)
    if ok.all() or not ok.any():
        return np.nan_to_num(y)
    i = np.arange(len(y))
    y[~ok] = np.interp(i[~ok], i[ok], y[ok])
    return y


def _rolling_std(y, w):
    if w <= 1:
        return np.zeros_like(y)
    return pd.Series(y).rolling(window=w, center=True, min_periods=1).std(ddof=0).to_numpy()


def _step_score(a, b, eps=1e-9):
    """Absolute mean difference of two segments divided by their pooled standard deviation."""
    n1, n2 = len(a), len(b)
    md = float(abs(np.mean(a) - np.mean(b)))
    if n1 + n2 - 2 <= 0:
        return md
    s1 = np.std(a, ddof=1) if n1 > 1 else 0
    s2 = np.std(b, ddof=1) if n2 > 1 else 0
    pooled = np.sqrt(((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / (n1 + n2 - 2))
    return md if pooled < eps else float(md / pooled)


def drilling_window(depth, rpm, rpm_set=None):
    """Sample range [start, end) in which the bit advances at the set rotary speed."""
    n = len(depth)
    rpm = np.nan_to_num(rpm)
    ref = rpm_set if rpm_set else np.percentile(rpm, 90)
    on = rpm >= 0.9 * ref
    if not on.any():
        return 0, n
    d = np.nan_to_num(depth)
    cand = np.where(on & (d >= 0.5))[0]
    s = int(cand[0]) if len(cand) else int(np.argmax(on))
    off = np.where(~on)[0]
    off = off[off > s + (n - s) * 0.5]           # rotation stops in the second half of the record
    e = int(off[0]) if len(off) else n
    dmax = np.max(d[s:e]) if e > s else 0
    reach = np.where(d[s:e] >= dmax - 0.02)[0]    # drop the tail in which depth no longer increases
    if len(reach):
        e = min(e, s + int(reach[0]) + 1)
    return s, max(e, s + 1)


def auto_segment(depth, rpm, channels, rop_set, rpm_set, params=None):
    """Identify stable drilling sections.

    depth, rpm : 1-D arrays sampled at FS (mm, r/min)
    channels   : dict of 1-D arrays segmented jointly, e.g. {'wob': wob_kN, 'torque': torque_Nm}
    rop_set    : set rate of penetration, mm/min (converts lengths in mm to samples)
    rpm_set    : set rotary speed, r/min
    Returns a dict with the drilling window (s), the final threshold, the PELT breakpoints (s)
    and the stable sections as [{'t0': s, 't1': s}, ...] (sample index = t * FS).
    """
    P = dict(DEFAULTS)
    if params:
        P.update({k: v for k, v in params.items() if k in DEFAULTS})
    mm_per_pt = max(float(rop_set or 30) / 60.0 / FS, 1e-3)
    ws, we = drilling_window(depth, rpm, rpm_set)
    m = we - ws
    out = dict(window=[ws / FS, we / FS], params=P, channels=list(channels))
    if m < 20:
        out.update(sections=[], thr=P['thr'], breakpoints=[])
        return out

    Z = []
    for y in channels.values():
        y = _interp_nan(np.asarray(y, float)[ws:we])
        sd = y.std()
        Z.append((y - y.mean()) / sd if sd > 0 else y - y.mean())
    Z = np.vstack(Z).T
    W = max(5, int(round(P['win_mm'] / mm_per_pt)))
    stab = np.vstack([_rolling_std(Z[:, j], W) for j in range(Z.shape[1])]).T.max(axis=1)   # least stable channel

    min_size = max(5, int(round(P['min_mm'] / mm_per_pt)))
    bk = rpt.Pelt(model='rbf', min_size=min_size, jump=max(1, min_size // 5)).fit(Z).predict(pen=float(P['pen']))
    segs, a = [], 0
    for b in bk:
        segs.append(dict(start=a, end=b))
        a = b

    def classify(thr):
        for s in segs:
            r = stab[s['start']:s['end']]
            s['ratio'] = float(np.mean(r < thr)) if len(r) else 0.0
            s['stable'] = s['ratio'] > P['ratio']
        tot = sum(s['end'] - s['start'] for s in segs)
        st = sum(s['end'] - s['start'] for s in segs if s['stable'])
        return st / tot if tot else 0

    thr = P['thr']
    for it in range(int(P['max_iter']) + 1):
        if classify(thr) >= P['target'] or it == P['max_iter']:
            break
        thr += P['step']

    d = np.nan_to_num(depth[ws:we])
    # initial drilling section
    ti = int(np.searchsorted(d, d[0] + P['init_mm']))
    if any((not s['stable']) and s['start'] < ti for s in segs):
        for i, s in enumerate(segs):
            if s['start'] >= ti or (i > 0 and s['ratio'] >= P['init_stop']):
                break
            s['stable'] = False
    # stopping section
    te = int(np.searchsorted(d, d[-1] - P['end_mm']))
    if any((not s['stable']) and s['end'] > te for s in segs):
        for s in segs:
            if s['start'] >= te:
                s['stable'] = False

    # merge adjacent stable segments unless a step change separates them
    runs = []
    for i, s in enumerate(segs):
        if not s['stable']:
            continue
        if runs and runs[-1]['end'] == s['start']:
            prev = segs[i - 1]
            dd = max(_step_score(Z[prev['start']:prev['end'], j], Z[s['start']:s['end'], j]) for j in range(Z.shape[1]))
            if dd < P['step_thr']:
                runs[-1]['end'] = s['end']
                continue
        runs.append(dict(start=s['start'], end=s['end']))
    sections = [dict(t0=round((ws + r['start']) / FS, 1), t1=round((ws + r['end']) / FS, 1))
                for r in runs if d[r['end'] - 1] - d[r['start']] >= P['keep_mm']]
    out.update(sections=sections, thr=round(thr, 3), breakpoints=[round((ws + b) / FS, 1) for b in bk[:-1]])
    return out


def section_stats(depth, rpm, wob, torque, t0, t1):
    """Statistics of one stable section [t0, t1) in seconds: duration, penetration, ROP fitted as the
    slope of depth against time, and arithmetic means of rotary speed, WOB and torque."""
    i0, i1 = int(round(t0 * FS)), int(round(t1 * FS))
    t = np.arange(i0, i1) / FS
    x = np.asarray(depth[i0:i1], float)
    ok = np.isfinite(x)
    mean = lambda y: float(np.nanmean(np.asarray(y[i0:i1], float)))
    return dict(duration_s=(i1 - i0) / FS, length_mm=float(x[ok][-1] - x[ok][0]),
                ROP_mm_min=float(np.polyfit(t[ok], x[ok], 1)[0] * 60),
                RPM_r_min=mean(rpm), WOB_kN=mean(wob), torque_Nm=mean(torque))


def specific_energy(wob_kN, torque_Nm, rop_mm_min, rpm_r_min, diameter_mm=BIT_DIAMETER_MM):
    """Specific energy (Teale 1965), MPa: thrust term WOB/A plus rotary term 2*pi*N*T/(A*ROP)."""
    A = np.pi * (diameter_mm / 2) ** 2                                   # mm^2
    return wob_kN * 1e3 / A + 2 * np.pi * rpm_r_min * torque_Nm * 1e3 / (A * rop_mm_min)


def hole_response(sections):
    """Hole-level response from the statistics of its stable sections (list of section_stats dicts):
    duration-weighted means of ROP, RPM, WOB and torque, then DoC = ROP/RPM and specific energy."""
    w = np.array([s['duration_s'] for s in sections])
    avg = lambda k: float(np.average([s[k] for s in sections], weights=w))
    r = {k: avg(k) for k in ('ROP_mm_min', 'RPM_r_min', 'WOB_kN', 'torque_Nm')}
    r['DoC_mm_rev'] = r['ROP_mm_min'] / r['RPM_r_min']
    r['SE_MPa'] = float(specific_energy(r['WOB_kN'], r['torque_Nm'], r['ROP_mm_min'], r['RPM_r_min']))
    r['stable_length_mm'] = float(sum(s['length_mm'] for s in sections))
    r['stable_duration_s'] = float(w.sum())
    r['n_subsections'] = len(sections)
    return r


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Stable section identification for one drilling record.')
    ap.add_argument('csv', help='10 Hz record with columns depth_mm, rpm, wob_kN, torque_Nm')
    ap.add_argument('rop_set', type=float, help='set ROP, mm/min')
    ap.add_argument('rpm_set', type=float, help='set rotary speed, r/min')
    a = ap.parse_args()
    rec = pd.read_csv(a.csv)
    res = auto_segment(rec.depth_mm.values, rec.rpm.values, {'wob': rec.wob_kN.values, 'torque': rec.torque_Nm.values},
                       a.rop_set, a.rpm_set)
    secs = [section_stats(rec.depth_mm.values, rec.rpm.values, rec.wob_kN.values, rec.torque_Nm.values, s['t0'], s['t1'])
            for s in res['sections']]
    print('drilling window (s):', res['window'], ' threshold:', res['thr'])
    for s, q in zip(res['sections'], secs):
        print(f"  {s['t0']:7.1f}-{s['t1']:7.1f} s  {q['length_mm']:6.2f} mm  ROP {q['ROP_mm_min']:.2f}  "
              f"RPM {q['RPM_r_min']:.1f}  WOB {q['WOB_kN']:.3f} kN  T {q['torque_Nm']:.2f} N·m")
    if secs:
        print('hole response:', {k: round(v, 4) for k, v in hole_response(secs).items()})
