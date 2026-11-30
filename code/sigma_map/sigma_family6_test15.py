#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test15.py — 族6检15：TF 网络轴定量化（调控层级×dom_ratio）。

检14 遗留第二根轴：发育 TF 组年代同档（极差 150 Mya）而 dom_ratio
极差 2.65——层级轴（组织者/中间/终端身份，nominal 文献锚三级）
预测组内分化方向。纯本地重分析零新查询。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test15_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test15_freeze.json')


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    tiers = frozen['tier_assignment']
    tier_code = frozen['tier_code']
    d13 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test13_output.json'), encoding='utf-8'))
    genes = d13['panel']['genes']

    # ---- J1 覆盖 ----
    rows = {}
    for tier, names in tiers.items():
        for n in names:
            v = genes.get(n)
            if v is None or v['dom'] is None:
                print(f'  缺数据: {n}')
                continue
            rows[n] = dict(tier=tier, code=tier_code[tier], dom=v['dom'],
                           fam=v['fam'])
    j1 = len(rows) == 28
    print(f'J1: 层级覆盖 {len(rows)}/28 -> hit={j1}')

    # ---- J2 层级中位 ----
    m = {t: float(np.median([r['dom'] for r in rows.values()
                             if r['tier'] == t]))
         for t in ('organizer', 'mid', 'terminal')}
    j2 = m['organizer'] > m['terminal']
    print(f'J2: 组织者中位={m["organizer"]:.3f} 中间={m["mid"]:.3f} '
          f'终端={m["terminal"]:.3f} -> hit={j2}')

    # ---- J3 层级相关 ----
    codes = [r['code'] for r in rows.values()]
    doms = [r['dom'] for r in rows.values()]
    res3 = sps.spearmanr(codes, doms)
    j3 = bool(res3.statistic > 0 and res3.pvalue < 0.05)
    print(f'J3: 层级 ρ={res3.statistic:.3f} p={res3.pvalue:.4f} '
          f'(n={len(rows)}) -> hit={j3}')

    # ---- J4 对比年代轴 ----
    # 检14 组内年代 ρ=-0.256 p=0.189
    j4 = bool(abs(res3.statistic) > 0.256 and res3.pvalue < 0.189)
    print(f'J4: 层级轴（ρ={res3.statistic:.3f} p={res3.pvalue:.4f}）vs '
          f'年代轴（ρ=-0.256 p=0.189）-> hit={j4}')

    # ---- J5 WUS 反例 ----
    org = sorted([(n, r['dom']) for n, r in rows.items()
                  if r['tier'] == 'organizer'], key=lambda x: x[1])
    wus_rank = [n for n, d in org].index('WUS')
    n_org = len(org)
    j5 = bool(org[0][0] == 'WUS' or wus_rank <= 1)
    print(f'J5: 组织者层内升序 {[(n, round(d, 2)) for n, d in org]} '
          f'-> WUS 位次 {wus_rank}/{n_org - 1} -> hit={j5}')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-tier-axis ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检15 TF 网络轴定量化——调控层级×dom_ratio',
        rows=rows, n=len(rows),
        tier_median=m,
        tier_corr=dict(rho=round(float(res3.statistic), 3),
                       p=round(float(res3.pvalue), 4)),
        tier_detail={t: sorted([(n, round(r['dom'], 3))
                                for n, r in rows.items()
                                if r['tier'] == t], key=lambda x: -x[1])
                     for t in ('organizer', 'mid', 'terminal')},
        judged=dict(
            J1_tier_coverage=dict(
                pred=frozen['pre_registered']['J1_tier_coverage']['prediction'],
                observed=f'{len(rows)}/28', hit=bool(j1)),
            J2_tier_median=dict(
                pred=frozen['pre_registered']['J2_tier_median']['prediction'],
                observed=m, hit=bool(j2)),
            J3_tier_correlation=dict(
                pred=frozen['pre_registered']['J3_tier_correlation']['prediction'],
                observed=dict(rho=round(float(res3.statistic), 3),
                              p=round(float(res3.pvalue), 4)),
                hit=bool(j3)),
            J4_contrast_with_age=dict(
                pred=frozen['pre_registered']['J4_contrast_with_age']['prediction'],
                observed=dict(tier_rho=round(float(res3.statistic), 3),
                              tier_p=round(float(res3.pvalue), 4),
                              age_rho=-0.256, age_p=0.189),
                hit=bool(j4)),
            J5_wus_exception=dict(
                pred=frozen['pre_registered']['J5_wus_exception']['prediction'],
                observed=dict(organizer_ascending=org, wus_rank=wus_rank),
                hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
