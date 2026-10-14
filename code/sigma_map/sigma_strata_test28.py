#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test28.py — 族1检28：极端非对称对编目+家族速率差全景。

数据源：cache_homology 40 基因缓存（同检19，perc_id 极差口径）。
三项描述性编目：①极差 top-20 对清单 ②19 家族极差中位全景 ③深分歧
子集（分歧份 perc<30）分布。无通过/失败，编目齐备即 CATALOGUED。
"""
import json
import os
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test28_output.json')

SYMBOL = {
    'AT1G04240': 'IAA14', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
    'AT1G30210': 'TCP24', 'AT1G30330': 'ARF6', 'AT1G30490': 'PHV',
    'AT1G32240': 'KAN2', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69120': 'AP1', 'AT1G69690': 'TCP15', 'AT1G71692': 'AGL12',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT2G03710': 'SEP4',
    'AT2G17950': 'WUS', 'AT2G22540': 'SVP', 'AT2G33860': 'ARF5',
    'AT2G34710': 'PHB', 'AT2G45660': 'SOC1', 'AT3G06120': 'MUTE',
    'AT3G15030': 'TCP4', 'AT5G03840': 'TFL1', 'AT5G08070': 'TCP17',
    'AT5G10140': 'FLC', 'AT5G15800': 'SEP1', 'AT5G16560': 'KAN1',
    'AT5G20240': 'PI', 'AT5G25890': 'IAA28', 'AT5G37020': 'ARF8',
    'AT5G53210': 'SPCH', 'AT5G60690': 'REV', 'AT5G61850': 'LFY',
    'AT3G54340': 'AP3', 'AT4G08150': 'BP', 'AT4G18960': 'AG',
    'AT4G32880': 'ATHB8', 'AT4G36920': 'AP2', 'AT3G24140': 'UNK',
}


def main():
    ids = sorted({f.split('homology_')[1].split('.')[0]
                  for f in os.listdir(CACHE)
                  if f.startswith('homology_AT')})
    all_pairs = []
    for at in ids:
        p = os.path.join(CACHE, f'homology_{at}.json')
        if not os.path.exists(p):
            continue
        d = json.load(open(p, encoding='utf-8'))
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            t = h['target']
            if t.get('perc_id') is None:
                continue
            by_sp[t.get('species', '')].append(float(t['perc_id']))
        for sp, percs in by_sp.items():
            if len(percs) < 2:
                continue
            hi, lo = max(percs), min(percs)
            all_pairs.append(dict(
                at=at, gene=SYMBOL.get(at, 'UNK'), sp=sp,
                perc_hi=hi, perc_lo=lo, gap=round(hi - lo, 2),
                deep=lo < 30))

    print(f'多拷贝对总数: {len(all_pairs)}')

    # ① 极端对 top-20
    top20 = sorted(all_pairs, key=lambda x: -x['gap'])[:20]
    print('[1/3] 极差 top-20 对：')
    for x in top20:
        print(f"  {x['gene']:8s} {x['sp']:40s} "
              f"保守={x['perc_hi']:.1f} 分歧={x['perc_lo']:.1f} "
              f"极差={x['gap']:.1f}")
    j1 = all(all(k in x for k in ('at', 'gene', 'sp', 'perc_hi',
                                  'perc_lo', 'gap')) for x in top20)

    # ② 家族全景（≥3 对方可入排序）
    fam_gaps = defaultdict(list)
    for x in all_pairs:
        fam_gaps[x['gene']].append(x['gap'])
    fam_sorted = sorted(
        ((g, round(float(np.median(v)), 2), len(v))
         for g, v in fam_gaps.items() if len(v) >= 3),
        key=lambda x: -x[1])
    print('[2/3] 家族极差中位全景（≥3 对，降序）：')
    for g, m, n in fam_sorted:
        print(f'  {g:8s} 中位={m} n={n}')
    j2 = len(fam_sorted) >= 15

    # ③ 深分歧子集
    deep = [x for x in all_pairs if x['deep']]
    deep_by_gene = defaultdict(int)
    for x in deep:
        deep_by_gene[x['gene']] += 1
    deep_sorted = sorted(deep_by_gene.items(), key=lambda x: -x[1])
    print(f'[3/3] 深分歧子集（分歧份 perc<30）: {len(deep)} 对 '
          f'({len(deep)/len(all_pairs):.1%})')
    for g, n in deep_sorted[:12]:
        print(f'  {g:8s} {n}')

    j3 = len(deep) > 0 and len(deep_sorted) > 0

    n_deep_pct = round(len(deep) / len(all_pairs) * 100, 1)
    verdict = 'CATALOGUED' if (j1 and j2 and j3) else 'PARTIAL'
    print(f'判定: {verdict}（编目三项齐备={j1 and j2 and j3}；'
          f'深分歧占比 {n_deep_pct}%）')

    out = dict(
        date='2026-10-12',
        test='族1检28 极端非对称对编目+家族速率差全景',
        n_pairs=len(all_pairs),
        top20=top20,
        family_panorama=[dict(gene=g, median_gap=m, n=n)
                         for g, m, n in fam_sorted],
        deep_subset=dict(n=len(deep), pct=n_deep_pct,
                         by_gene=dict(deep_sorted)),
        judged=dict(catalog_complete=bool(j1),
                    family_panorama_complete=bool(j2),
                    deep_subset_complete=bool(j3)),
        verdict=verdict)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
