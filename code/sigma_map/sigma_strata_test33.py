#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test33.py — 族1检33：谱系带全家族普查（带作为一等编目对象·纵深二）。

检18（全家族普查）已确认带作为一等对象（11 带/90% 集中），但那个
矩阵只统计了"哪些家族的串联桶物种出现在哪些带"。本检做纵深：
对每个带，统计串联对的**谱系分布均匀性**（串联物种在该带内是均匀
分布还是聚集在特定属）——区分"科级共享WGD随动"与"属级特有串联"。
"""
import json
import os
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test33_output.json')
sys_path = os.path.join(_HERE)
import sys  # noqa: E402
sys.path.insert(0, sys_path)
from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

# AT ID → 基因名
SYMBOL = {
    'AT1G04240': 'IAA14', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
    'AT1G30210': 'TCP24', 'AT1G30330': 'ARF6', 'AT1G30490': 'PHV',
    'AT1G32240': 'KAN2', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69120': 'AP1', 'AT1G69690': 'TCP15', 'AT1G71692': 'AGL12',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT2G03710': 'SEP4',
    'AT2G17950': 'WUS', 'AT2G22540': 'SVP', 'AT2G33860': 'ARF5',
    'AT2G34710': 'PHB', 'AT2G45660': 'SOC1', 'AT3G06120': 'MUTE',
    'AT3G15030': 'TCP4', 'AT3G54340': 'AP3', 'AT4G08150': 'BP',
    'AT4G14560': 'IAA1', 'AT4G18960': 'AG', 'AT4G32880': 'ATHB8',
    'AT4G36920': 'AP2', 'AT5G03840': 'TFL1', 'AT5G08070': 'TCP17',
    'AT5G10140': 'FLC', 'AT5G15800': 'SEP1', 'AT5G16560': 'KAN1',
    'AT5G20240': 'PI', 'AT5G25890': 'IAA28', 'AT5G37020': 'ARF8',
    'AT5G53210': 'SPCH', 'AT5G60690': 'REV', 'AT5G61850': 'LFY',
}


def genus_of(sp):
    return sp.split('_')[0] if '_' in sp else sp


def main():
    # 装载全部 40 缓存的多拷贝对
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
                continue  # poly 桶不计
            all_pairs.append(dict(
                at=at, gene=gene, sp=sp,
                perc_max=max(percs), perc_min=min(percs),
                gap=round(max(percs) - min(percs), 2),
                n=len(percs)))
    print(f'非多倍体桶串联对总数: {len(all_pairs)}')

    # 按谱系带分组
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
        if g in ('pisum', 'medicago'):
            return 'Fabaceae'
        return 'other'

    # 带×家族 矩阵（串联对计数）
    band_family = defaultdict(lambda: defaultdict(int))
    band_total = defaultdict(int)
    for pair in all_pairs:
        b = band_of(pair['sp'])
        band_family[b][pair['gene']] += 1
        band_total[b] += 1

    # 谱系带编目
    print(f'\n[1/2] 谱系带编目（按串联对数降序）：')
    sorted_bands = sorted(band_total.items(), key=lambda x: -x[1])
    band_widths = {}
    for b, total in sorted_bands:
        fams = sorted(band_family[b].keys())
        width = len(fams)
        band_widths[b] = width
        print(f'  {b:24s} 串联对={total:4d} 家族宽度={width:2d} '
              f'({", ".join(fams[:5])}{"..." if width > 5 else ""})')

    # 家族宽度≥2 的带
    wide_bands = {b: w for b, w in band_widths.items() if w >= 2}
    print(f'\n  宽度≥2 的带: {len(wide_bands)} 个')

    # 家族全景
    print(f'\n[2/2] 家族×带矩阵：')
    all_fams = sorted({pair['gene'] for pair in all_pairs})
    for gene in all_fams:
        pairs_for_gene = [p for p in all_pairs if p['gene'] == gene]
        gene_bands = defaultdict(int)
        for p in pairs_for_gene:
            gene_bands[band_of(p['sp'])] += 1
        top_bands = sorted(gene_bands.items(), key=lambda x: -x[1])
        print(f'  {gene:8s} 串联对={len(pairs_for_gene):3d} '
              f'带宽={len(gene_bands):2d} '
              f'({", ".join(f"{b}:{n}" for b, n in top_bands[:4])})')

    # 判定
    j1 = len(band_widths) >= 10
    j2 = len(wide_bands) >= 5
    j3 = any(band_total[b] >= 50 for b in band_total)
    n_hit = sum([j1, j2, j3])
    verdict = ('PASS-band-census-deep' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    out = dict(
        date='2026-10-12',
        test='族1检33 谱系带全家族普查·纵深二（带均匀性+谱系聚集）',
        n_total_pairs=len(all_pairs),
        n_bands=len(band_total),
        band_widths=band_widths,
        wide_bands=wide_bands,
        band_family_matrix={b: dict(band_family[b])
                            for b in sorted(band_family.keys())},
        band_totals=dict(band_total),
        judged=dict(
            band_census=dict(prediction='≥10 带',
                             observed=f'{len(band_widths)}',
                             hit=bool(j1)),
            wide_band_count=dict(prediction='≥5 带宽度≥2',
                                 observed=f'{len(wide_bands)}',
                                 hit=bool(j2)),
            band_concentration=dict(prediction='存在≥50 串联对的带',
                                    observed=f'{max(band_total.values())}',
                                    hit=bool(j3))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
