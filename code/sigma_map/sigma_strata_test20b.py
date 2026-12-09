#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test20b.py — 族1检20b：非对称保留纵深·tandem 层（跨层证据补齐）。

检20 判别协议原样应用于 tandem 层（WGD_AGE>70，含未收录默认 999，与检19 分桶一致）：
显著非对称对（tandem 桶拷贝数≥2 且极差≥5pp）的结构判别——
覆盖相近=结构保留型分化候选；分歧份覆盖骤降=截短/退化。

动机：外部评审（2026-12-09）指出手稿主角是 tandem 层而结构证据只覆盖 WGD 层。
判据冻结: sigma_strata_test20b_predictions.json（运行前写入）。
输出: sigma_strata_test20b_output.json
"""
import glob
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test20b_predictions.json')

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
        for sp, lst in by_sp.items():
            if len(lst) < 2:
                continue
            age = WGD_AGE.get(sp, 999)
            if age <= 70:
                continue  # 只看 tandem 层（与检19 分桶一致，未收录物种默认 999 入桶）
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

    print(f'显著非对称对（tandem 层极差≥5pp）: {len(pairs)}')
    if not pairs:
        print('无样本')
        return 1

    for p in pairs:
        p['cov_ratio'] = round(p['div_cov'] / p['cons_cov'], 3) \
            if p['cons_cov'] else 0

    n = len(pairs)
    retaining = [p for p in pairs if p['cov_ratio'] >= 0.9]
    degr = [p for p in pairs if p['cov_ratio'] < 0.7]
    mid = [p for p in pairs if 0.7 <= p['cov_ratio'] < 0.9]
    intact = [p for p in pairs if p['cons_cov'] >= 0.7]

    p_ret = len(retaining) / n
    p_deg = len(degr) / n
    p_intact = len(intact) / n

    j1 = p_ret >= 0.5
    j2 = p_deg < 0.2
    j3 = p_intact >= 0.8

    judged = {
        'structure_retaining_majority': dict(
            prediction='覆盖相近型（结构保留型分化候选）占比≥50%',
            observed=f'{p_ret:.1%} ({len(retaining)}/{n})', hit=bool(j1)),
        'degradation_minority': dict(
            prediction='截短/退化型<20%',
            observed=f'{p_deg:.1%} ({len(degr)}/{n})', hit=bool(j2)),
        'conserved_copy_integrity': dict(
            prediction='保守份覆盖≥70% 占比≥80%',
            observed=f'{p_intact:.1%}', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-subvsneo-tandem' if n_hit >= 2 else f'PARTIAL {n_hit}/3'

    # 与 poly 层（检20）对照
    poly_ref = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test20_output.json'), encoding='utf-8'))

    out = dict(date='2026-12-09',
               test='族1检20b 非对称保留纵深·tandem 层（跨层证据补齐）',
               n_pairs=n,
               n_species=len({p["sp"] for p in pairs}),
               p_structure_retaining=round(p_ret, 3),
               p_degradation=round(p_deg, 3),
               p_middle=round(len(mid) / n, 3),
               p_conserved_intact=round(p_intact, 3),
               poly_layer_reference=dict(
                   n_pairs=poly_ref['n_pairs'],
                   p_structure_retaining=poly_ref['p_subfunctionalization'],
                   p_degradation=poly_ref['p_degradation']),
               judged=judged, n_hit=n_hit, verdict=verdict,
               frozen=frozen.get('freeze_note', ''),
               note='覆盖代理 nominal；判据与检20 逐项相同，仅分桶换 tandem（WGD_AGE>70，与检19 一致）')
    out_path = os.path.join(_HERE, 'sigma_strata_test20b_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f"  结构保留型（覆盖相近）: {p_ret:.1%} | poly 层参照: {poly_ref['p_subfunctionalization']:.1%}")
    print(f"  中间型: {len(mid)/n:.1%} | 截短/退化: {p_deg:.1%}")
    print(f"  保守份覆盖完整: {p_intact:.1%}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())