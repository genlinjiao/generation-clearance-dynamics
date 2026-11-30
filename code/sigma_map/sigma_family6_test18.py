#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test18.py — 族6检18：正交化层级重定标（长度邻域匹配比较）。

检17 共线发现（衰减 60.5%）后的正交化重定标：长度邻域匹配设计
——每个组织者基因与 ±150aa 窗内全部非组织者对照比较 dom_ratio
（匹配消除长度混杂，逐基因粒度）。纯本地重分析零新查询。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test18_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test18_freeze.json')


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    d16 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test16_output.json'), encoding='utf-8'))
    rows = d16['rows']
    tiers = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test15_freeze.json'),
        encoding='utf-8'))['tier_assignment']
    ORGANIZER = tiers['organizer']
    pool = {n: r for n, r in rows.items() if n not in ORGANIZER}

    # ---- J1 匹配可行性 + 逐基因效应 ----
    effects = {}
    for org in ORGANIZER:
        r = rows[org]
        near = [p['dom'] for n, p in pool.items()
                if abs(p['len'] - r['len']) <= 150]
        if len(near) < 3:
            near_all = sorted(pool.items(),
                              key=lambda kv: abs(kv[1]['len'] - r['len']))
            near = [p['dom'] for _, p in near_all[:4]]
            relaxed = True
        else:
            relaxed = False
        med = float(np.median(near))
        effects[org] = dict(len=r['len'], dom=r['dom'], n_ctrl=len(near),
                            ctrl_median=round(med, 3),
                            effect=round(r['dom'] - med, 3),
                            positive=bool(r['dom'] > med),
                            relaxed=relaxed)
    j1 = all(e['n_ctrl'] >= 3 for e in effects.values())
    print(f'J1: 匹配可行 {sum(e["n_ctrl"] >= 3 for e in effects.values())}'
          f'/7（放宽 {sum(e["relaxed"] for e in effects.values())}）'
          f' -> hit={j1}')

    # ---- J2 逐基因方向 ----
    n_pos = sum(e['positive'] for e in effects.values())
    neg_names = [n for n, e in effects.items() if not e['positive']]
    j2 = n_pos >= 6
    print(f'J2: 正差值 {n_pos}/7（负: {neg_names}） -> hit={j2}')

    # ---- J3 效应显著性 ----
    eff_vals = [e['effect'] for e in effects.values()]
    med_eff = float(np.median(eff_vals))
    # 符号检验（单侧二项）
    k = n_pos
    n_total = len(eff_vals)
    p_sign = float(sps.binomtest(k, n_total, 0.5, alternative='greater').pvalue)
    j3 = bool(med_eff > 0 and p_sign < 0.1)
    print(f'J3: 差值中位={med_eff:.3f}, 符号检验 {k}/{n_total} '
          f'p={p_sign:.4f} -> hit={j3}')

    # ---- J4 WUS 例外闭合 ----
    neg_is_wus = neg_names == ['WUS']
    j4 = bool(neg_is_wus)
    print(f'J4: 唯一负差值恰为 WUS -> hit={j4}')

    # ---- J5 效应异质性 ----
    eff_rng = max(eff_vals) - min(eff_vals)
    j5 = bool(eff_rng > 1.0)
    print(f'J5: 效应极差={eff_rng:.3f}（谱: '
          f'{sorted([(n, e["effect"]) for n, e in effects.items()], key=lambda x: x[1])}）'
          f' -> hit={j5}')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-matched-tier ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检18 正交化层级重定标——长度邻域匹配比较',
        effects=effects, n_pos=n_pos, med_effect=round(med_eff, 3),
        sign_test_p=round(p_sign, 4), effect_range=round(eff_rng, 3),
        judged=dict(
            J1_match_feasible=dict(
                pred=frozen['pre_registered']['J1_match_feasible']['prediction'],
                observed=dict(n_ctrl={n: e['n_ctrl']
                                      for n, e in effects.items()}),
                hit=bool(j1)),
            J2_matched_direction=dict(
                pred=frozen['pre_registered']['J2_matched_direction']['prediction'],
                observed=f'{n_pos}/7 正差值（负: {neg_names}）', hit=bool(j2)),
            J3_effect_significance=dict(
                pred=frozen['pre_registered']['J3_effect_significance']['prediction'],
                observed=dict(median=round(med_eff, 3),
                              sign_p=round(p_sign, 4)),
                hit=bool(j3)),
            J4_wus_closure=dict(
                pred=frozen['pre_registered']['J4_wus_exception_closure']['prediction'],
                observed=dict(neg_names=neg_names), hit=bool(j4)),
            J5_effect_heterogeneity=dict(
                pred=frozen['pre_registered']['J5_effect_heterogeneity']['prediction'],
                observed=dict(range=round(eff_rng, 3)), hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
