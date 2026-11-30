#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test14.py — 族6检14：家族演化史位定量化（起源年代×dom_ratio 相关轴）。

检13 三型格局的连续化：家族文献级起源年代（nominal 锚）×dom_ratio
的秩相关检验。判定按子集分层（检13 风险声明）：年代轴预测域=信号/
代谢子集；发育 TF 组年代同档而比值悬殊=年代轴边界（J5 诚实产出）。
纯本地重分析零新查询。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test14_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test14_freeze.json')

# 基因名 → 冻结锚定表键（MADS 系锚键带前缀）
NAME_TO_ANCHOR = {
    'AP1': 'MADS-A_AP1', 'AP3': 'MADS-B_AP3', 'PI': 'MADS-B_PI',
    'AG': 'MADS-C_AG', 'SEP1': 'MADS-E_SEP1', 'SEP3': 'MADS-E_SEP3',
    'SEP4': 'MADS-E_SEP4',
}

# 信号/代谢子集（冻结；非发育 TF）
SIGNAL_METAB = {
    'PPDK', 'CA1', 'NADP-ME2', 'NCED3', 'NCED6', 'NCED9',
    'SnRK1.1', 'SnRK1.2', 'MPK3', 'MPK4', 'MPK6', 'MKK4', 'MKK5',
    'CPK1', 'CPK5', 'CPK17', 'BRI1', 'FLS2',
    'PYR1', 'PYL4', 'PYL6', 'SnRK2.2', 'OST1', 'CYP707A1', 'CYP707A2',
}


def fam_of(name, fam):
    """家族级分组键（用于家族级相关）。"""
    if name.startswith('NCED'):
        return 'NCED'
    if name in ('MPK3', 'MPK4', 'MPK6'):
        return 'MPK'
    if name in ('MKK4', 'MKK5'):
        return 'MKK'
    if name in ('SnRK1.1', 'SnRK1.2'):
        return 'SnRK1'
    if name in ('SnRK2.2', 'OST1'):
        return 'SnRK2'
    if name in ('CYP707A1', 'CYP707A2'):
        return 'CYP707A'
    if name in ('PYR1', 'PYL4', 'PYL6'):
        return 'PYL'
    if name in ('CPK1', 'CPK5', 'CPK17'):
        return 'CPK'
    if name in ('BRI1', 'FLS2'):
        return 'RLK'
    if fam.startswith('MADS') or name in ('SOC1', 'SVP'):
        return 'MADS'
    if name.startswith('TCP'):
        return 'TCP'
    if fam == 'ARF':
        return 'ARF'
    if fam == 'HD-ZIP III':
        return 'HDZIP3'
    if name == 'KAN1':
        return 'KAN'
    return name  # 单基因家族


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    anchors = frozen['age_anchors_mya']
    d13 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test13_output.json'), encoding='utf-8'))
    genes = d13['panel']['genes']

    # ---- J1 覆盖 ----
    rows = {}
    for name, v in genes.items():
        key = NAME_TO_ANCHOR.get(name, name)
        age = anchors.get(key)
        if age is None:
            print(f'  缺年代锚: {name}')
            continue
        if v['dom'] is None:
            continue
        rows[name] = dict(fam=v['fam'], age=age, dom=v['dom'],
                          grp=fam_of(name, v['fam']),
                          subset=('signal' if name in SIGNAL_METAB
                                  else 'dev_tf'))
    j1 = len(rows) >= 52
    print(f'J1: 年代覆盖 {len(rows)}/54, 有效 dom {len(rows)} -> hit={j1}')

    sig = {n: r for n, r in rows.items() if r['subset'] == 'signal'}
    tf = {n: r for n, r in rows.items() if r['subset'] == 'dev_tf'}
    print(f'子集: 信号/代谢 {len(sig)}, 发育 TF {len(tf)}')

    # ---- J2 子集相关 ----
    ages = [r['age'] for r in sig.values()]
    doms = [r['dom'] for r in sig.values()]
    res2 = sps.spearmanr(ages, doms)
    j2 = bool(res2.statistic < 0 and res2.pvalue < 0.1)
    print(f'J2: 子集 ρ={res2.statistic:.3f} p={res2.pvalue:.4f} '
          f'(n={len(sig)}) -> hit={j2}')

    # ---- J3 两端分化 ----
    b1 = [r['dom'] for r in rows.values() if r['age'] > 1000]
    b3 = [r['dom'] for r in rows.values() if r['age'] <= 450]
    m1 = float(np.median(b1))
    m3 = float(np.median(b3))
    j3 = m1 < m3
    print(f'J3: 档1(>1000) 中位={m1:.3f} (n={len(b1)}) vs '
          f'档3(≤450) 中位={m3:.3f} (n={len(b3)}) -> hit={j3}')

    # ---- J4 家族级 ----
    fams = {}
    for n, r in sig.items():
        fams.setdefault(r['grp'], []).append(r['dom'])
    f_ages, f_doms, f_names = [], [], []
    for g, ds in sorted(fams.items()):
        anchor_name = next(n for n in sig if fam_of(n, sig[n]['fam']) == g)
        f_ages.append(sig[anchor_name]['age'])
        f_doms.append(float(np.median(ds)))
        f_names.append(g)
    res4 = sps.spearmanr(f_ages, f_doms)
    j4 = bool(res4.statistic < 0)
    print(f'J4: 家族级 ρ={res4.statistic:.3f} (n={len(f_names)}) '
          f'-> hit={j4}')
    for a, d, n in sorted(zip(f_ages, f_doms, f_names)):
        print(f'   {n:<9} age={a:>5} dom_med={d:.3f}')

    # ---- J5 TF 边界 ----
    tf_ages = [r['age'] for r in tf.values()]
    tf_doms = [r['dom'] for r in tf.values()]
    age_rng = max(tf_ages) - min(tf_ages)
    dom_rng = max(tf_doms) - min(tf_doms)
    j5 = bool(age_rng < 150 and dom_rng > 2.0)
    print(f'J5: TF 组年代极差={age_rng} dom 极差={dom_rng:.2f} '
          f'-> hit={j5}')
    res_tf = sps.spearmanr(tf_ages, tf_doms)
    print(f'   （TF 组内 ρ={res_tf.statistic:.3f} p={res_tf.pvalue:.3f} '
          f'——年代轴不解释 TF 组）')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-age-axis ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检14 家族演化史位定量化——起源年代×dom_ratio 相关轴',
        subset_rows=rows, n_rows=len(rows),
        subset_corr=dict(rho=round(float(res2.statistic), 3),
                         p=round(float(res2.pvalue), 4), n=len(sig)),
        band_median=dict(b1_gt1000=m1, b3_le450=m3,
                         n_b1=len(b1), n_b3=len(b3)),
        family_level=dict(rho=round(float(res4.statistic), 3),
                          n=len(f_names),
                          table=[dict(fam=n, age=a, dom_med=round(d, 3))
                                 for a, d, n in
                                 sorted(zip(f_ages, f_doms, f_names))]),
        tf_boundary=dict(age_range=age_rng, dom_range=round(dom_rng, 2),
                         within_tf_rho=round(float(res_tf.statistic), 3),
                         within_tf_p=round(float(res_tf.pvalue), 3)),
        judged=dict(
            J1_age_coverage=dict(
                pred=frozen['pre_registered']['J1_age_coverage']['prediction'],
                observed=f'{len(rows)}/54 有效', hit=bool(j1)),
            J2_subset_correlation=dict(
                pred=frozen['pre_registered']['J2_subset_correlation']['prediction'],
                observed=dict(rho=round(float(res2.statistic), 3),
                              p=round(float(res2.pvalue), 4)),
                hit=bool(j2)),
            J3_two_end=dict(
                pred=frozen['pre_registered']['J3_two_end_divergence']['prediction'],
                observed=dict(b1_median=m1, b3_median=m3),
                hit=bool(j3)),
            J4_family_level=dict(
                pred=frozen['pre_registered']['J4_family_level']['prediction'],
                observed=dict(rho=round(float(res4.statistic), 3)),
                hit=bool(j4)),
            J5_tf_boundary=dict(
                pred=frozen['pre_registered']['J5_tf_boundary']['prediction'],
                observed=dict(age_range=age_rng, dom_range=round(dom_rng, 2)),
                hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
