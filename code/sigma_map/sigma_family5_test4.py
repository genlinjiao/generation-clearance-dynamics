#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family5_test4.py — 族5检4：SPCH/MUTE 109 条新基线重算（VND7 已完成）。

对照：族5检3（28 表 17 种口径）→ 本检（109 表真定年口径 ≤70）。
判据同检3：copies~age 负相关显著 + 新近/古老中位分层。
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

try:
    from scipy import stats as sps
except ImportError:
    sps = None

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)
sys.path.insert(0, _HERE)

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

OUT = os.path.join(_HERE, 'sigma_family5_test4_output.json')
REAL_DATED_MAX = 70.0  # 真定年口径（检22 增补：占位条目不参与相关）

GENES = ('SPCH', 'MUTE')


def main():
    pi = json.load(open(os.path.join(SL, 'phase_i_output.json'),
                        encoding='utf-8'))
    out = dict(date='2026-10-12',
               test='族5检4 SPCH/MUTE 109 条新基线重算',
               genes={})
    for gene in GENES:
        sp_map = {s['sp']: s for s in pi['genes'][gene]['species']}
        pairs = [(WGD_AGE[s], sp_map[s]['copies'])
                 for s in WGD_AGE
                 if s in sp_map and WGD_AGE[s] <= REAL_DATED_MAX]
        pairs_all = [(WGD_AGE[s], sp_map[s]['copies'])
                     for s in WGD_AGE if s in sp_map]
        r = sps.spearmanr([p[0] for p in pairs], [p[1] for p in pairs])
        recent = sorted(c for a, c in pairs if a < 15)
        ancient = sorted(c for a, c in pairs if a >= 50)
        med_rec = float(np.median(recent)) if recent else None
        med_anc = float(np.median(ancient)) if ancient else None
        out['genes'][gene] = dict(
            n_real=len(pairs),
            rho=round(float(r.correlation), 3),
            p=round(float(r.pvalue), 8),
            n_recent=len(recent), med_recent=med_rec,
            n_ancient=len(ancient), med_ancient=med_anc)
        print(f'{gene}: n={len(pairs)} rho={r.correlation:.3f} '
              f'p={r.pvalue:.2e} | 新近中位={med_rec} 古老中位={med_anc}')

    # 判定：两基因均负且显著
    ok = all(v['rho'] < 0 and v['p'] < 0.01 for v in out['genes'].values())
    out['verdict'] = ('PASS-recomputed-109' if ok
                      else 'FAIL-recomputed-109')
    print(f"判定: {out['verdict']}")
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
