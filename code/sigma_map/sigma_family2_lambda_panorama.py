#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_lambda_panorama.py — 族2检15：连续性状模式分离系统化
（十五属 logL/logH λ 全景重盘点）。

检14 发现（Betula 叶长守恒×树高白噪化）的系统化：十五属盲评 output
纯本地重分析零新查询。λ 分类沿用系列口径：conserved λ≥0.9。
"""
import glob
import json
import os

import numpy as np

try:
    from scipy import stats as sps
except ImportError:
    sps = None

_HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(_HERE, 'sigma_family2_lambda_panorama_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_lambda_panorama_output.json')
EXCLUDE = {'sensitivity', 'threshold', 'gentiana'}  # 方法脚本/BLOCKED


def lam_class(lam):
    if lam is None:
        return None
    return 'conserved' if lam >= 0.9 else 'loose'


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    rows = {}
    for p in sorted(glob.glob(os.path.join(
            _HERE, 'sigma_family2_*_output.json'))):
        name = os.path.basename(p).split('sigma_family2_')[1] \
            .split('_output')[0]
        if name in EXCLUDE:
            continue
        d = json.load(open(p, encoding='utf-8'))
        fits = d.get('fits', {})

        def get(tname):
            f = fits.get(tname, {})
            lam = (f.get('lambdaBM') or {}).get('lam',
                                                f.get('lambda_hat'))
            n = f.get('n')
            if lam is None or (n is not None and n < 8):
                return None
            return dict(lam=round(float(lam), 3), n=n,
                        cls=lam_class(lam))
        rows[name] = dict(logL=get('logL'), logH=get('logH'))

    paired = {g: r for g, r in rows.items()
              if r['logL'] and r['logH']}
    one_side = {g: r for g, r in rows.items()
                if (r['logL'] or r['logH']) and g not in paired}

    # ── J1 全景 ──
    j1 = len(paired) >= 9

    # ── J2 方向假说 ──
    plus = [g for g in paired
            if paired[g]['logL']['lam'] > paired[g]['logH']['lam']]
    minus = [g for g in paired
             if paired[g]['logL']['lam'] < paired[g]['logH']['lam']]
    same = [g for g in paired
            if paired[g]['logL']['lam'] == paired[g]['logH']['lam']]
    j2 = len(plus) > len(minus) and len(plus) >= 2 * max(len(minus), 1)

    # ── J3 叶长守恒普遍性 ──
    l_cons = [g for g in paired if paired[g]['logL']['cls'] == 'conserved']
    frac = len(l_cons) / len(paired) if paired else 0
    j3 = frac < 1 / 3

    # 模式分类
    from collections import defaultdict
    patterns = defaultdict(list)
    for g, r in paired.items():
        key = f"L:{r['logL']['cls']}/H:{r['logH']['cls']}"
        patterns[key].append(g)

    n_hit = sum([j1, j2, j3])
    verdict = f'PASS-panorama ({n_hit}/3)' if n_hit >= 2 \
        else f'PARTIAL {n_hit}/3'

    out = dict(
        date='2026-10-14',
        test='族2检15 连续性状模式分离系统化（十五属 λ 全景）',
        rows=rows, n_paired=len(paired), n_one_side=len(one_side),
        one_side={g: {k: (v or {}).get('lam') for k, v in r.items()}
                  for g, r in one_side.items()},
        patterns={k: v for k, v in patterns.items()},
        J1=dict(pred=frozen['pre_registered']['J1_panorama']
                ['prediction'],
                observed=f'{len(paired)} 属双可判', hit=bool(j1)),
        J2_direction=dict(
            pred=frozen['pre_registered']['J2_direction']['prediction'],
            observed=dict(plus=plus, minus=minus, same=same),
            direction_refuted=(len(plus) == len(minus)),
            hit=bool(j2)),
        J3=dict(pred=frozen['pre_registered']['J3_leaf_conservation']
                ['prediction'],
                observed=dict(n_conserved=len(l_cons),
                              frac=round(frac, 3), genera=l_cons),
                hit=bool(j3)),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    print(f'双可判: {len(paired)} 属 | 单侧: {len(one_side)} 属')
    for k, v in patterns.items():
        print(f'  {k}: {v}')
    print(f'J1 命中={j1} | J2 方向: 正向{len(plus)}/反向{len(minus)}'
          f'/相同{len(same)} 命中={j2} | J3 叶长守恒 {len(l_cons)}'
          f'/{len(paired)}={frac:.0%} 命中={j3}')
    print(f'判定: {verdict}')


if __name__ == '__main__':
    main()
