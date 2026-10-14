#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test19.py — 族1检19：非对称保留分化速率量化。

全部 40 基因缓存上，种内 perc_id 极差（max-min）按桶分层：
poly（≤35 古老/新近 WGD）vs tandem（>70 真串联）——
古老 WGD 非对称保留（保守份+分歧份） vs 新近串联（对称）。

输出: sigma_strata_test19_output.json
"""
import glob
import json
import os
import sys
from collections import Counter

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test19_predictions.json')

FAMILY_OF_NAME = {
    'SEP1': 'MADS-E', 'SEP3': 'MADS-E', 'SEP4': 'MADS-E', 'AP1': 'MADS-A',
    'AGL12': 'MADS-A', 'SOC1': 'MADS-A', 'AP3': 'MADS-B', 'PI': 'MADS-B',
    'AG': 'MADS-C', 'TCP1': 'TCP', 'TCP3': 'TCP', 'TCP4': 'TCP',
    'TCP15': 'TCP', 'TCP17': 'TCP', 'TCP24': 'TCP',
    'IAA1': 'Aux/IAA', 'IAA12': 'Aux/IAA', 'IAA28': 'Aux/IAA',
    'SHY2/IAA14': 'Aux/IAA', 'ARF5': 'ARF', 'ARF6': 'ARF', 'ARF8': 'ARF',
    'KAN1': 'KAN', 'KAN2': 'KAN', 'PHB': 'HD-ZIP III', 'PHV': 'HD-ZIP III',
    'REV': 'HD-ZIP III', 'ATHB8': 'HD-ZIP III', 'AP2': 'AP2/ERF',
    'WUS': 'WUS', 'TFL1': 'TFL1', 'FLC': 'FLC', 'LFY': 'LFY',
    'MUTE': 'MUTE', 'SPCH': 'SPCH', 'VND7': 'VND7', 'PIN1': 'PIN1',
    'BP': 'BP', 'SVP': 'SVP', 'UNK-AT3G24140': 'UNK',
}


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    rows = []  # (gene_name, family, sp, bucket, perc_list)
    for p in sorted(glob.glob(os.path.join(
            _CACHE.rsplit('/stomata_loop', 0) or '.',
            'stomata_loop/data/cache_homology/homology_AT*.json'))
            if False else sorted(glob.glob(os.path.join(
                _HERE, 'stomata_loop/data/cache_homology/homology_AT*.json')))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        perc_by_sp = {}
        for h in hs:
            t = h['target']
            sp = t.get('species', '').lower()
            perc = t.get('perc_id')
            if perc is None:
                continue
            perc_by_sp.setdefault(sp, []).append(perc)
        name = os.path.basename(p).replace('homology_AT', 'AT').replace(
            '.json', '')
        name = _gene_name(at_id)
        fam = FAMILY_OF_NAME.get(name, 'UNK')
        for sp, percs in perc_by_sp.items():
            if len(percs) < 2:
                continue
            age = WGD_AGE.get(sp, 999)
            bucket = 'poly' if age <= 35 else (
                'ancient' if age <= 70 else 'tandem')
            spread = max(percs) - min(percs)
            med_gene = None
            rows.append(dict(gene=name, family=fam, sp=sp, bucket=bucket,
                             n=len(percs), spread=round(spread, 2),
                             max_perc=round(max(percs), 1),
                             min_perc=round(min(percs), 1)))

    poly = [r for r in rows if r['bucket'] == 'poly']
    tandem = [r for r in rows if r['bucket'] == 'tandem']
    m_poly = float(np.median([r['spread'] for r in poly])) if poly else None
    m_tdm = float(np.median([r['spread'] for r in tandem])) if tandem else None

    sig_poly = [r for r in poly if r['spread'] >= 5]
    p_sig = len(sig_poly) / len(poly) if poly else 0
    fams_sig = {r['family'] for r in sig_poly}

    # 保守份普遍性：每物种 max perc 高于该基因全体物种中位
    gene_median = {}
    for r in rows:
        gene_median.setdefault(r['gene'], []).extend(
            [r['max_perc'], r['min_perc']])
    gene_median = {g: float(np.median(v)) for g, v in gene_median.items()}
    conserved = sum(1 for r in poly if r['max_perc'] > gene_median[r['gene']])
    p_cons = conserved / len(poly) if poly else 0

    j1 = m_poly is not None and m_tdm is not None and m_poly > m_tdm
    j2 = p_sig >= 0.30
    j3 = len(fams_sig) >= 3
    j4 = p_cons >= 0.50

    judged = {
        'poly_tandem_gap': dict(prediction='poly 极差中位 > tandem 中位',
                                observed={'poly_n': len(poly),
                                          'poly_med': m_poly,
                                          'tandem_n': len(tandem),
                                          'tandem_med': m_tdm},
                                hit=bool(j1)),
        'significant_asymmetry': dict(prediction='poly 极差≥5pp 占比≥30%',
                                      observed=f'{p_sig:.1%}',
                                      hit=bool(j2)),
        'cross_family': dict(prediction='极差≥5pp 在≥3 家族',
                             observed=sorted(fams_sig), hit=bool(j3)),
        'conserved_copy_prevalence': dict(
            prediction='poly 中留保守份物种占比≥50%',
            observed=f'{p_cons:.1%}', hit=bool(j4)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-asymmetry' if n_hit >= 3 else f'PARTIAL {n_hit}/4'

    out = dict(date='2026-10-12',
               test='族1检19 非对称保留分化速率量化（perc_id 极差分桶）',
               n_pairs=len(rows), n_poly=len(poly), n_tandem=len(tandem),
               med_spread_poly=m_poly, med_spread_tandem=m_tdm,
               p_sig_poly=round(p_sig, 3), fams_sig=sorted(fams_sig),
               p_conserved=round(p_cons, 3),
               judged=judged, n_hit=n_hit, verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_strata_test19_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/4）')
    print(f"  poly n={len(poly)} 极差中位={m_poly} | "
          f"tandem n={len(tandem)} 中位={m_tdm}")
    print(f"  显著非对称(≥5pp): {p_sig:.1%} | 家族: {sorted(fams_sig)}")
    print(f"  保守份普遍性: {p_cons:.1%}")
    print('输出:', out_path)
    return 0


def _gene_name(at_id):
    names = {
        'AT1G04240': 'SHY2/IAA14', 'AT1G04250': 'IAA12', 'AT1G24260': 'SEP3',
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
    return names.get(at_id, at_id)


if __name__ == '__main__':
    sys.exit(main())
