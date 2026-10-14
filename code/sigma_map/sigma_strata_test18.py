#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test18.py — 族1检18：谱系带现象族扩展（串联带全家族普查）。

cache_homology 全部 40 基因 × WGD_AGE 109 基线四桶分解 → 家族×谱系带
矩阵 → 带的家族宽度/家族梯度/带集中性三判定。

输出: sigma_strata_test18_output.json
"""
import glob
import json
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')
sys.path.insert(0, SL)

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test18_predictions.json')

import re as _re

FAMILY_RULES = [
    (_re.compile(r'^(olea|fraxinus|jasminum)'), 'Oleaceae'),
    (_re.compile(r'^(arabidopsis|brassica|camelina|eutrema|capsella)'),
     'Brassicaceae'),
    (_re.compile(r'^(prunus|malus|pyrus|rosa|fragaria|rubus|cotoneaster'
                 r'|sorbus)'), 'Rosaceae'),
    (_re.compile(r'^(glycine|phaseolus|vigna|pisum|medicago|trifolium'
                 r'|cajanus|lupinus|vicia|lathyrus|cicer|arachis|lotus)'),
     'Fabaceae'),
    (_re.compile(r'^(solanum|nicotiana|capsicum|petunia)'), 'Solanaceae'),
    (_re.compile(r'^(oryza|zea|sorghum|setaria|triticum|hordeum|secale'
                 r'|aegilops|brachypodium|lolium|panicum|digitaria'
                 r'|eragrostis|leersia|echinochloa|avena|saccharum)'),
     'Poaceae'),
    (_re.compile(r'^(cucumis|citrullus|cucurbita)'), 'Cucurbitaceae'),
    (_re.compile(r'^(gossypium|theobroma|populus|salix|manihot|ricinus'
                 r'|jatropha)'), 'Malpighiales-Malvales'),
    (_re.compile(r'^(vitis)'), 'Vitaceae'),
    (_re.compile(r'^(quercus|castanea|fagus|betula)'), 'Fagales'),
    (_re.compile(r'^(juglans|carya)'), 'Juglandaceae'),
    (_re.compile(r'^(actinidia)'), 'Actinidiaceae'),
    (_re.compile(r'^(daucus)'), 'Apiaceae'),
    (_re.compile(r'^(helianthus|lactuca|cynara|carthamus|chrysanthemum)'),
     'Asteraceae'),
    (_re.compile(r'^(ipomoea)'), 'Convolvulaceae'),
    (_re.compile(r'^(aquilegia|nelumbo|papaver)'), 'basal-eudicot'),
    (_re.compile(r'^(amborella)'), 'Amborellales'),
    (_re.compile(r'^(physcomitrium|selaginella|spirodela|azolla)'),
     'non-eudicot'),
]


def family_of(sp):
    for pat, fam in FAMILY_RULES:
        if pat.match(sp):
            return fam
    return 'other'


GENE_NAMES = {
    'AT1G04240': 'SHY2/IAA14', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
    'AT1G30210': 'TCP24', 'AT1G30330': 'ARF6', 'AT1G30490': 'PHV',
    'AT1G32240': 'KAN2', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69120': 'AP1', 'AT1G69690': 'TCP15', 'AT1G71692': 'AGL12',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT2G03710': 'SEP4',
    'AT2G17950': 'WUS', 'AT2G22540': 'SVP', 'AT2G33860': 'ARF5',
    'AT2G34710': 'PHB', 'AT2G45660': 'SOC1', 'AT3G06120': 'MUTE',
    'AT3G15030': 'TCP4', 'AT3G24140': 'UNK-AT3G24140', 'AT3G54340': 'AP3',
    'AT4G08150': 'BP', 'AT4G14560': 'IAA1', 'AT4G18960': 'AG',
    'AT4G32880': 'ATHB8', 'AT4G36920': 'AP2', 'AT5G03840': 'TFL1',
    'AT5G08070': 'TCP17', 'AT5G10140': 'FLC', 'AT5G15800': 'SEP1',
    'AT5G16560': 'KAN1', 'AT5G20240': 'PI', 'AT5G25890': 'IAA28',
    'AT5G37020': 'ARF8', 'AT5G53210': 'SPCH', 'AT5G60690': 'REV',
    'AT5G61850': 'LFY',
}

FAMILY_CLASS = {  # 家族分类（用于梯度排序）
    'SEP1': 'MADS-E', 'SEP3': 'MADS-E', 'SEP4': 'MADS-E',
    'AP1': 'MADS-A', 'FUL': 'MADS-A', 'AP3': 'MADS-B', 'PI': 'MADS-B',
    'AG': 'MADS-C', 'AGL12': 'MADS-A', 'SOC1': 'MADS-A',
    'TCP1': 'TCP', 'TCP3': 'TCP', 'TCP4': 'TCP', 'TCP15': 'TCP',
    'TCP17': 'TCP', 'TCP24': 'TCP',
    'IAA1': 'Aux/IAA', 'IAA12': 'Aux/IAA', 'IAA28': 'Aux/IAA',
    'SHY2/IAA14': 'Aux/IAA',
    'ARF5': 'ARF', 'ARF6': 'ARF', 'ARF8': 'ARF',
    'KAN1': 'KAN', 'KAN2': 'KAN', 'PHB': 'HD-ZIP III',
    'PHV': 'HD-ZIP III', 'REV': 'HD-ZIP III', 'ATHB8': 'HD-ZIP III',
}


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    gene_rows = {}
    for p in sorted(glob.glob(os.path.join(_CACHE, 'homology_AT*.json'))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        name = GENE_NAMES.get(at_id, at_id)
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        copies = Counter()
        for h in hs:
            sp = h['target'].get('species', '').lower()
            copies[sp] += 1
        tandem = {s: c for s, c in copies.items()
                  if WGD_AGE.get(s, 999) > 70 and c >= 2}
        n = len(copies)
        gene_rows[name] = dict(
            at_id=at_id, n_species=n,
            tandem_frac=round(len(tandem) / n, 3) if n else 0,
            tandem_species=tandem,
            tandem_fams=Counter(family_of(s) for s in tandem))

    # 家族×谱系带矩阵
    band_matrix = defaultdict(lambda: defaultdict(int))  # band -> gene -> pairs
    for name, v in gene_rows.items():
        for sp, c in v['tandem_species'].items():
            band_matrix[family_of(sp)][name] += c
    band_width = {b: len(g) for b, g in band_matrix.items()}
    wide_bands = {b: w for b, w in sorted(band_width.items(),
                                          key=lambda x: -x[1]) if w >= 2}
    band_pairs = {b: sum(g.values()) for b, g in band_matrix.items()}
    top4 = sorted(band_pairs.items(), key=lambda x: -x[1])[:4]
    top4_pairs = sum(p for _, p in top4)
    all_pairs = sum(band_pairs.values())
    j3 = all_pairs and top4_pairs / all_pairs >= 0.5

    # 家族梯度
    frac_sorted = sorted(gene_rows.items(), key=lambda x: x[1]['tandem_frac'])
    n_all = len(frac_sorted)
    seps = [n for n, v in frac_sorted if n.startswith('SEP')]
    floor_third = n_all // 3
    sep_ranks = [i for i, (n, _) in enumerate(frac_sorted) if n.startswith('SEP')]
    j2 = all(r < floor_third for r in sep_ranks) if sep_ranks else False

    j1 = len(wide_bands) >= 3

    judged = {
        'band_family_width': dict(prediction='宽度≥2 的带≥3 个',
                                  observed=wide_bands, hit=bool(j1)),
        'e_class_floor': dict(prediction='三 SEP 均处 tandem_frac 最低 1/3 分位',
                              observed={n: gene_rows[n]['tandem_frac']
                                        for n in seps},
                              ranks=sep_ranks, hit=bool(j2)),
        'band_concentration': dict(prediction='top4 带承载≥50% 串联对',
                                   observed=dict(top4),
                                   total_pairs=all_pairs,
                                   hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-band-census' if n_hit >= 2 else f'PARTIAL {n_hit}/3'

    out = dict(date='2026-10-12',
               test='族1检18 谱系带现象族扩展（串联带全家族普查）',
               n_genes=len(gene_rows),
               band_matrix={b: dict(g) for b, g in band_matrix.items()},
               band_width=band_width, band_pairs=band_pairs,
               gene_frac={n: v['tandem_frac']
                          for n, v in gene_rows.items()},
               frac_sorted=[(n, v['tandem_frac']) for n, v in frac_sorted],
               judged=judged, n_hit=n_hit, verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_strata_test18_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f"  宽度≥2 的带: {wide_bands}")
    print(f"  SEP ranks: {sep_ranks}/{n_all}")
    print(f"  top4 带承载: {top4_pairs}/{all_pairs}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
