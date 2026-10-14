#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test20.py — 族1检20：非对称保留纵深（亚功能化/新功能化/退化判别）。

显著非对称对（poly 桶极差≥5pp）的结构判别：
覆盖度代理=非 gap 字符/AT 行非 gap 字符；分歧份覆盖骤降=截短/退化，
覆盖相近而一致度差=亚功能化候选。

输出: sigma_strata_test20_output.json
"""
import glob
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test20_predictions.json')

NAME_MAP = {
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


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    pairs = []
    for p in sorted(glob.glob(os.path.join(
            _HERE, 'stomata_loop/data/cache_homology/homology_AT*.json'))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        gene = NAME_MAP.get(at_id, at_id)
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        by_sp = {}
        for h in hs:
            t = h['target']
            sp = t.get('species', '').lower()
            perc = t.get('perc_id')
            s_al = h['source'].get('align_seq', '')
            t_al = t.get('align_seq', '')
            if perc is None or not s_al or not t_al:
                continue
            at_len = sum(1 for c in s_al if c != '-')
            cov = sum(1 for c in t_al if c != '-') / at_len if at_len else 0
            by_sp.setdefault(sp, []).append(
                dict(id=t['id'], perc=perc, cov=round(cov, 3)))
        age = None
        for sp, lst in by_sp.items():
            if len(lst) < 2:
                continue
            age = WGD_AGE.get(sp, 999)
            if age > 35:
                continue  # 只看 poly 桶
            percs = [x['perc'] for x in lst]
            if max(percs) - min(percs) < 5:
                continue  # 只看显著非对称
            lst_sorted = sorted(lst, key=lambda x: -x['perc'])
            cons = lst_sorted[0]
            div = lst_sorted[-1]
            pairs.append(dict(gene=gene, sp=sp, n_copies=len(lst),
                              cons_id=cons['id'], cons_perc=cons['perc'],
                              cons_cov=cons['cov'],
                              div_id=div['id'], div_perc=div['perc'],
                              div_cov=div['cov']))

    print(f'显著非对称对（poly 桶极差≥5pp）: {len(pairs)}')
    if not pairs:
        print('无样本')
        return 1

    for p in pairs:
        p['cov_ratio'] = round(p['div_cov'] / p['cons_cov'], 3) \
            if p['cons_cov'] else 0

    n = len(pairs)
    subf = [p for p in pairs if p['cov_ratio'] >= 0.9]
    degr = [p for p in pairs if p['cov_ratio'] < 0.7]
    mid = [p for p in pairs if 0.7 <= p['cov_ratio'] < 0.9]
    intact = [p for p in pairs if p['cons_cov'] >= 0.7]

    p_sub = len(subf) / n
    p_deg = len(degr) / n
    p_intact = len(intact) / n

    j1 = p_sub >= 0.5
    j2 = p_deg < 0.2
    j3 = p_intact >= 0.8

    judged = {
        'subfunctionalization_majority': dict(
            prediction='覆盖相近型（亚功能化候选）占比≥50%',
            observed=f'{p_sub:.1%} ({len(subf)}/{n})', hit=bool(j1)),
        'degradation_minority': dict(
            prediction='截短/退化型<20%',
            observed=f'{p_deg:.1%} ({len(degr)}/{n})', hit=bool(j2)),
        'conserved_copy_integrity': dict(
            prediction='保守份覆盖≥70% 占比≥80%',
            observed=f'{p_intact:.1%}', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-subvsneo' if n_hit >= 2 else f'PARTIAL {n_hit}/3'

    out = dict(date='2026-10-12',
               test='族1检20 非对称保留纵深（亚功能化/退化判别）',
               n_pairs=n,
               p_subfunctionalization=round(p_sub, 3),
               p_degradation=round(p_deg, 3),
               p_middle=round(len(mid) / n, 3),
               p_conserved_intact=round(p_intact, 3),
               judged=judged, n_hit=n_hit, verdict=verdict,
               note='覆盖代理 nominal：target 插入会虚高，但大段缺失依然表现为覆盖骤降')
    out_path = os.path.join(_HERE, 'sigma_strata_test20_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f"  亚功能化候选（覆盖相近）: {p_sub:.1%}")
    print(f"  中间型: {len(mid)/n:.1%} | 截短/退化: {p_deg:.1%}")
    print(f"  保守份覆盖完整: {p_intact:.1%}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
