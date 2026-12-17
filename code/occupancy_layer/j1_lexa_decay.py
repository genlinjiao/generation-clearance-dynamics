#!/usr/bin/env python3
"""lexA 时间序列的表观衰减时间尺度（半衰期）估计 (冻结先行 j1_lexa_decay_freeze.json)."""
import hashlib
import json
import os

import numpy as np
from scipy import stats as sps

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_lexa_decay_freeze.json')
OUT = os.path.join(BASE, 'j1_lexa_decay_result.json')
TC = os.path.join(BASE, 'j1_lexa_timecourse_result.json')
CONT = os.path.join(BASE, 'j1_lexa_continuous_result.json')
TRK = '/tmp/occ_corrected/tracks/lexA_%s_0.npy'
TS = np.array([15.0, 30.0, 60.0])
SEED = 20261217
NBOOT = 10000


def main():
    frz_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    tc = json.load(open(TC, encoding='utf-8'))
    cont = json.load(open(CONT, encoding='utf-8'))
    pks15 = tc['secondary']['peaks']['15']
    pks60 = tc['secondary']['peaks']['60']
    c60 = np.array([p['center'] for p in pks60], float)
    matched = [bool(np.min(np.abs(c60 - p['center'])) <= 200) for p in pks15]   # retained?
    labels = ['retained' if m else 'lost' for m in matched]

    tracks = {lab: np.load(TRK % lab) for lab in ['15', '30', '60', 'native']}

    def cov(lab, pk):
        a = max(0, int(pk['start']) - 1); b = min(len(tracks[lab]), int(pk['end']))
        return float(tracks[lab][a:b].max()) if b > a else 0.0

    C = np.array([[cov(lab, p) for p in pks15] for lab in ['15', '30', '60']])   # 3 x 20
    Cnat = np.array([cov('native', p) for p in pks15])

    # per-site exponential fit: log(C) = a + slope*t; k = -slope
    with np.errstate(divide='ignore'):
        Y = np.log(C)
    k = np.zeros(len(pks15)); r2 = np.zeros(len(pks15)); resid30 = np.zeros(len(pks15))
    for i in range(len(pks15)):
        y = Y[:, i]
        sl = np.polyfit(TS, y, 1)[0]
        k[i] = -sl
        yhat = np.polyval(np.polyfit(TS, y, 1), TS)
        ss = np.sum((y - y.mean()) ** 2)
        r2[i] = 1 - np.sum((y - yhat) ** 2) / ss if ss > 0 else np.nan
        resid30[i] = (y[1] - 0.5 * (y[0] + y[2])) / np.log(10)   # log10 units; midpoint test

    def summarize(mask):
        kk = k[mask]
        th = np.log(2) / kk[np.isfinite(kk) & (kk > 0)] if np.any(kk > 0) else np.array([])
        return {
            'n': int(mask.sum()),
            'median_k_per_min': round(float(np.median(kk)), 5),
            'median_t_half_min': round(float(np.median(th)), 1) if len(th) else None,
            'n_k_positive': int(np.sum(kk > 0)),
            'median_log10_resid30': round(float(np.median(resid30[mask])), 4),
            'median_abs_log10_resid30': round(float(np.median(np.abs(resid30[mask]))), 4),
            'median_r2': round(float(np.nanmedian(r2[mask])), 3),
        }

    allmask = np.ones(len(pks15), dtype=bool)
    lmask = np.array([l == 'lost' for l in labels]); rmask = ~lmask

    rng = np.random.default_rng(SEED)
    def boot_stat(mask):
        kk_all = k[mask]
        vals_k = []; vals_th = []; vals_res = []
        for _ in range(NBOOT):
            s = rng.choice(len(kk_all), size=len(kk_all), replace=True)
            kk = kk_all[s]
            vals_k.append(np.median(kk))
            pos = kk[kk > 0]
            vals_th.append(np.median(np.log(2) / pos) if len(pos) else np.nan)
            vals_res.append(np.median(np.abs(resid30[mask][s])))
        out = {}
        def ci(v):
            v = np.asarray(v, float); v = v[np.isfinite(v)]
            return [round(float(np.percentile(v, 2.5)), 5), round(float(np.percentile(v, 97.5)), 5)]
        out['k_boot_ci95'] = ci(vals_k)
        out['t_half_boot_ci95'] = ci(vals_th)
        out['abs_resid30_boot_ci95'] = ci(vals_res)
        return out

    prim = summarize(allmask); prim.update(boot_stat(allmask))
    rsum = summarize(rmask); rsum.update(boot_stat(rmask))
    lsum = summarize(lmask); lsum.update(boot_stat(lmask))

    # MWU on k: retained vs lost
    mwu_k = sps.mannwhitneyu(k[rmask], k[lmask], alternative='two-sided')

    # aggregate: geometric mean (mean of log) across 20 sites per timepoint
    gm = np.exp(Y.mean(axis=1))
    sl_agg = -np.polyfit(TS, np.log(gm), 1)[0]
    agg = {'geomean_cov_15_30_60': [round(float(x), 2) for x in gm],
           'k_per_min': round(float(sl_agg), 5),
           't_half_min': round(float(np.log(2) / sl_agg), 1),
           'median_cov_15_30_60': [round(float(np.median(C[i])), 2) for i in range(3)]}

    # adequacy per freeze: median abs log10 residual at t=30 (midpoint test)
    med_abs = float(np.median(np.abs(resid30)))
    if med_abs < 0.10:
        adeq = 'acceptable'
    elif med_abs < 0.20:
        adeq = 'marginal'
    else:
        adeq = 'not-acceptable'
    prim['single_exponential_adequacy'] = adeq

    site_rows = [{'center': pks15[i]['center'], 'class': labels[i],
                  'cov15': round(float(C[0][i]), 2), 'cov30': round(float(C[1][i]), 2), 'cov60': round(float(C[2][i]), 2),
                  'cov_native': round(float(Cnat[i]), 2), 'k_per_min': round(float(k[i]), 5),
                  't_half': (round(float(np.log(2) / k[i]), 1) if k[i] > 0 else None),
                  'r2': None if np.isnan(r2[i]) else round(float(r2[i]), 3),
                  'log10_resid30': round(float(resid30[i]), 3)} for i in range(len(pks15))]

    res = {
        'title': 'lexA 时间序列的表观衰减时间尺度（半衰期）估计',
        'date': '2026-12-17', 'freeze': 'j1_lexa_decay_freeze.json', 'freeze_md5': frz_md5,
        'data': {'tracks': {lab: TRK % lab for lab in ['15', '30', '60', 'native']},
                 'track_info': cont['data']['track_info']},
        'primary_all20': prim,
        'secondary': {
            'retained': rsum, 'lost': lsum,
            'mwu_k_retained_vs_lost': {'U': float(mwu_k.statistic), 'p_two_sided': float(mwu_k.pvalue)},
            'aggregate_geomean': agg,
            'native_median_cov': round(float(np.median(Cnat)), 2),
        },
        'per_site': site_rows,
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'per_site'}, ensure_ascii=False, indent=1))
    print('written:', OUT)


if __name__ == '__main__':
    main()
