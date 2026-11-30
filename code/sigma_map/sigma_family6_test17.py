#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test17.py — 族6检17：J5 分层设计改进（三档同档比较+连续偏相关）。

检16 J5 空组（终端层全短蛋白）的改进检验：三档同档内比较（比较
对象随档适配）+ Spearman 秩变换 Frisch-Waugh 残差化偏相关（控制
长度后的层级判别力）。纯本地重分析零新查询。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test17_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test17_freeze.json')


def band_of(ln):
    if ln < 350:
        return '短<350'
    if ln <= 500:
        return '中350-500'
    return '长>500'


def partial_spearman(y, x_ctrl):
    """Frisch-Waugh 残差化偏相关：rank(y) 对 rank(x_ctrl) 回归取残差。"""
    ry = sps.rankdata(y)
    rx = sps.rankdata(x_ctrl)
    # 线性回归 ry ~ rx（含截距）
    A = np.vstack([rx, np.ones_like(rx)]).T
    coef, *_ = np.linalg.lstsq(A, ry, rcond=None)
    resid = ry - A @ coef
    return resid


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    d16 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test16_output.json'), encoding='utf-8'))
    rows = d16['rows']  # name → dom/len/tier
    tiers = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test15_freeze.json'),
        encoding='utf-8'))['tier_assignment']
    tier_of = {n: t for t, ns in tiers.items() for n in ns}
    ORGANIZER = set(tiers['organizer'])

    # ---- J1 三档可行性 ----
    bands = {}
    for n, r in rows.items():
        b = band_of(r['len'])
        bands.setdefault(b, []).append(n)
    org_in_band = {b: [n for n in ns if n in ORGANIZER]
                   for b, ns in bands.items()}
    j1 = all(len(v) >= 1 for v in org_in_band.values())
    print(f'J1: 三档组织者样本 '
          f'{ {b: len(v) for b, v in org_in_band.items()} } -> hit={j1}')

    # ---- J2 同档内方向 ----
    band_tests = {}
    for b, ns in bands.items():
        org_d = [rows[n]['dom'] for n in ns if n in ORGANIZER]
        other_d = [rows[n]['dom'] for n in ns if n not in ORGANIZER]
        mo = float(np.median(org_d))
        mt = float(np.median(other_d))
        band_tests[b] = dict(organizer_median=round(mo, 3),
                             other_median=round(mt, 3),
                             direction_ok=bool(mo > mt))
    j2 = all(v['direction_ok'] for v in band_tests.values())
    print(f'J2: 同档方向 {json.dumps(band_tests, ensure_ascii=False)} '
          f'-> hit={j2}')

    # ---- J3/J4 偏相关（TF 组 28 基因口径——检15 同口径；
    # 初跑曾误用全面板 tier 0 填充口径致 ρ_raw 偏移，修正）----
    tf_names = [n for n, r in rows.items() if r.get('tier')]
    doms = [rows[n]['dom'] for n in tf_names]
    lens = [rows[n]['len'] for n in tf_names]
    tier_code = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test15_freeze.json'),
        encoding='utf-8'))['tier_code']
    codes = [tier_code[rows[n]['tier']] for n in tf_names]
    rho_raw = sps.spearmanr(codes, doms).statistic
    resid = partial_spearman(doms, lens)
    # 残差 vs tier 秩 的相关 = 控制长度后的层级判别力
    rank_tier = sps.rankdata(codes)
    res3 = sps.spearmanr(resid, rank_tier)
    # 等价的 Pearson 近似（残差已是连续值）
    res3p = sps.pearsonr(resid, rank_tier)
    j3 = bool(res3.statistic > 0 and res3p.pvalue < 0.01)
    att = abs(abs(res3.statistic) - abs(rho_raw)) / abs(rho_raw)
    j4 = bool(att < 0.30)
    print(f'J3: TF组偏相关 ρ_partial={res3.statistic:.3f} '
          f'(Pearson p={res3p.pvalue:.2e}) vs ρ_raw={rho_raw:.3f} '
          f'-> hit={j3}')
    print(f'J4: 相对衰减={att:.1%} -> hit={j4}')

    # ---- J5 残差极值（TF 组口径残差）----
    resid_map = {n: float(r) for n, r in zip(tf_names, resid)}
    top5 = sorted(resid_map.items(), key=lambda x: -x[1])[:5]
    hot_set = {'SPCH', 'KAN1', 'PHB', 'REV', 'LFY', 'BP'}
    n_hot = sum(1 for n, _ in top5 if n in hot_set)
    sd = float(np.std(list(resid_map.values())))
    wus_dev = abs(resid_map['WUS']) / sd
    j5 = bool(n_hot >= 2 and wus_dev < 1.0)
    print(f'J5: 残差 top5 {[(n, round(v, 1)) for n, v in top5]} '
          f'(组织者热点 {n_hot}/5)；WUS 残差={resid_map["WUS"]:.1f} '
          f'={wus_dev:.2f}σ -> hit={j5}')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-robust-fixed ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检17 J5 分层设计改进——三档同档比较+连续偏相关',
        band_tests=band_tests, org_in_band=org_in_band,
        partial=dict(rho_partial=round(float(res3.statistic), 3),
                     pearson_p=float(f'{res3p.pvalue:.2e}'),
                     rho_raw=round(float(rho_raw), 3),
                     attenuation=round(att, 3)),
        residuals=dict(top5=[(n, round(v, 1)) for n, v in top5],
                       wus_resid=round(resid_map['WUS'], 1),
                       wus_sigma=round(wus_dev, 2), resid_sd=round(sd, 1)),
        judged=dict(
            J1_band_feasible=dict(
                pred=frozen['pre_registered']['J1_band_feasible']['prediction'],
                observed={b: len(v) for b, v in org_in_band.items()},
                hit=bool(j1)),
            J2_same_band=dict(
                pred=frozen['pre_registered']['J2_same_band_direction']['prediction'],
                observed=band_tests, hit=bool(j2)),
            J3_partial_corr=dict(
                pred=frozen['pre_registered']['J3_partial_correlation']['prediction'],
                observed=dict(rho_partial=round(float(res3.statistic), 3),
                              p=float(f'{res3p.pvalue:.2e}')),
                hit=bool(j3)),
            J4_attenuation=dict(
                pred=frozen['pre_registered']['J4_attenuation']['prediction'],
                observed=dict(att_pct=round(att * 100, 1)),
                hit=bool(j4)),
            J5_residuals=dict(
                pred=frozen['pre_registered']['J5_residual_extremes']['prediction'],
                observed=dict(top5=[(n, round(v, 1)) for n, v in top5],
                              n_hot=n_hot,
                              wus_sigma=round(wus_dev, 2)),
                hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
