#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test33b.py — 族1检33b：属级聚合敏感性（伪重复质疑回应）。

同一数据集（检33 的非多倍体桶串联候选，12 带快照）上对比两种聚合粒度：
  种级（基线，与检33 一致）vs 属级（属×家族 每带计 1 次）。
回应评审质疑：9 个稻属物种共享祖先串联事件被计 9 次是否制造集中度伪影。

判据冻结: sigma_strata_test33b_predictions.json（运行前写入）。
输出: sigma_strata_test33b_output.json
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop/data/cache_homology')

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test33b_predictions.json')

SYMBOL = {
    'AT1G04240': 'SHY2', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
    'AT1G30210': 'TCP24', 'AT1G30330': 'ARF6', 'AT1G30490': 'PHV',
    'AT1G32240': 'KAN2', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69120': 'AP1', 'AT1G69690': 'TCP15', 'AT1G71692': 'AGL12',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT2G03710': 'SEP4',
    'AT2G17950': 'WUS', 'AT2G22540': 'SVP', 'AT2G33860': 'ARF5',
    'AT2G34710': 'PHB', 'AT2G45660': 'SOC1', 'AT3G06120': 'MUTE',
    'AT3G15030': 'TCP4', 'AT3G24140': 'UNK', 'AT3G54340': 'AP3',
    'AT4G08150': 'BP', 'AT4G14560': 'IAA1', 'AT4G18960': 'AG',
    'AT4G32880': 'ATHB8', 'AT4G36920': 'AP2', 'AT5G03840': 'TFL1',
    'AT5G08070': 'TCP17', 'AT5G10140': 'FLC', 'AT5G15800': 'SEP1',
    'AT5G16560': 'KAN1', 'AT5G20240': 'PI', 'AT5G25890': 'IAA28',
    'AT5G37020': 'ARF8', 'AT5G53210': 'SPCH', 'AT5G60690': 'REV',
    'AT5G61850': 'LFY',
}


def genus_of(sp):
    return sp.split('_')[0] if '_' in sp else sp


def band_of(sp):
    g = genus_of(sp)
    if g in ('olea', 'fraxinus'):
        return 'Oleaceae'
    if g in ('solanum', 'capsicum', 'nicotiana', 'petunia'):
        return 'Solanaceae'
    if g in ('oryza', 'zea', 'sorghum', 'setaria', 'triticum',
             'hordeum', 'brachypodium', 'lolium', 'panicum',
             'digitaria', 'eragrostis', 'leersia', 'echinochloa',
             'avena', 'saccharum', 'aegilops', 'secale'):
        return 'Poaceae'
    if g in ('arabidopsis', 'brassica', 'camelina', 'eutrema'):
        return 'Brassicaceae'
    if g in ('glycine', 'phaseolus', 'vigna', 'pisum', 'medicago',
             'trifolium', 'cajanus', 'lupinus', 'vicia', 'lathyrus',
             'cicer', 'arachis', 'lotus'):
        return 'Fabaceae'
    if g in ('populus', 'salix'):
        return 'Salicaceae'
    if g in ('quercus', 'castanea', 'fagus', 'betula'):
        return 'Fagales'
    if g in ('juglans', 'carya'):
        return 'Juglandaceae'
    if g in ('vitis'):
        return 'Vitaceae'
    if g in ('daucus'):
        return 'Apiaceae'
    if g in ('helianthus', 'lactuca', 'cynara', 'carthamus'):
        return 'Asteraceae'
    if g in ('aquilegia', 'nelumbo', 'papaver'):
        return 'basal-eudicot'
    if g in ('amborella'):
        return 'Amborellales'
    if g in ('physcomitrium', 'selaginella'):
        return 'non-eudicot'
    return 'other'


def main():
    # 与检33 逐项相同的配对构建
    all_pairs = []
    ids = sorted({f.split('homology_')[1].split('.')[0]
                  for f in os.listdir(CACHE)
                  if f.startswith('homology_AT')})
    for at in ids:
        p = os.path.join(CACHE, f'homology_{at}.json')
        if not os.path.exists(p):
            continue
        d = json.load(open(p, encoding='utf-8'))
        gene = SYMBOL.get(at, at)
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            t = h['target']
            if t.get('perc_id') is None:
                continue
            by_sp[t.get('species', '')].append(float(t['perc_id']))
        for sp, percs in by_sp.items():
            if len(percs) < 2:
                continue
            age = WGD_AGE.get(sp, 999)
            if age <= 35:
                continue  # poly 桶不计（检33 口径）
            all_pairs.append(dict(at=at, gene=gene, sp=sp,
                                  genus=genus_of(sp)))

    n_total = len(all_pairs)
    print(f'非多倍体桶串联对总数: {n_total}')

    # ── 种级聚合（基线，=检33） ──
    sp_band_family = defaultdict(int)
    for pair in all_pairs:
        sp_band_family[(band_of(pair['sp']), pair['gene'])] += 1
    sp_band_total = defaultdict(int)
    for (b, g), c in sp_band_family.items():
        sp_band_total[b] += c
    sp_sorted = sorted(sp_band_total.items(), key=lambda x: -x[1])
    sp_top4 = sum(c for _, c in sp_sorted[:4]) / n_total
    sp_width = {b: len({g for (bb, g) in sp_band_family if bb == b})
                for b in sp_band_total}

    # ── 属级聚合（每 属×家族×带 组合计 1） ──
    gen_band_family = defaultdict(int)
    for pair in all_pairs:
        gen_band_family[(band_of(pair['sp']), pair['genus'], pair['gene'])] += 1
    gen_band_total = defaultdict(int)
    gen_band_fams = defaultdict(set)
    for (b, g, f) in gen_band_family:
        gen_band_total[b] += 1
        gen_band_fams[b].add(f)
    gen_sorted = sorted(gen_band_total.items(), key=lambda x: -x[1])
    gen_top4 = sum(c for _, c in gen_sorted[:4]) / sum(gen_band_total.values())
    gen_width = {b: len(gen_band_fams[b]) for b in gen_band_total}

    # Poaceae 带属级分解（稻属伪重复直接检验）
    poa_gen = defaultdict(lambda: defaultdict(int))
    for (b, g, f), c in gen_band_family.items():
        if b == 'Poaceae':
            poa_gen[g][f] = 1
    poa_rows = sorted(((g, len(fs)) for g, fs in poa_gen.items()),
                      key=lambda x: -x[1])

    j1 = gen_top4 >= 0.5
    judged = dict(
        concentration_survives=dict(
            prediction='属级聚合下前四带集中度份额≥0.5',
            observed=f'属级 top-4 份额 = {gen_top4:.3f}（种级基线 {sp_top4:.3f}）',
            hit=bool(j1)))

    out = dict(date='2026-12-09',
               test='族1检33b 属级聚合敏感性（伪重复质疑回应）',
               n_pairs=n_total,
               species_level=dict(top4_share=round(sp_top4, 3),
                                  band_totals=dict(sp_sorted),
                                  band_widths=sp_width),
               genus_level=dict(top4_share=round(gen_top4, 3),
                                band_totals=dict(gen_sorted),
                                band_widths=gen_width),
               poaceae_genus_decomposition=dict(
                   genera=poa_rows,
                   oryza_note='稻属在属级口径贡献 1 个观察/家族'),
               judged=judged,
               verdict='PASS-genus-aggregation' if j1 else 'CONCENTRATION-SAMPLING-DRIVEN',
               frozen=json.load(open(FROZEN, encoding='utf-8')).get('freeze_note', ''),
               note='属=独立串联事件枝的最保守代理；属级口径仍可能合并独立事件，属集中度下限的再下界')
    out_path = os.path.join(_HERE, 'sigma_strata_test33b_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n[种级基线] top-4 份额 = {sp_top4:.3f}')
    print(f'[属级聚合] top-4 份额 = {gen_top4:.3f}')
    print(f'\nPoaceae 带属级分解（属→家族数）:')
    for g, nf in poa_rows:
        print(f'  {g}: {nf} families')
    print(f'\n判定: {out["verdict"]}')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
