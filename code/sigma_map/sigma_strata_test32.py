#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test32.py — 族1检32：AA 替换谱与 Dayhoff 分解（dN/dS 纵深续）。

对 660 显著非对称对做逐列 AA 替换的 Dayhoff 六类分解：
① 保守份 vs 分歧份各 Dayhoff 类别的替换率
② Cys 二硫键约束验证
③ 家族间替换谱差异
"""
import json
import os
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test32_output.json')

DAYHOFF = {
    'C': 'Cys', 'S': 'SGPA', 'T': 'SGPA', 'P': 'SGPA',
    'A': 'SGPA', 'G': 'SGPA',
    'N': 'NDEQ', 'D': 'NDEQ', 'E': 'NDEQ', 'Q': 'NDEQ',
    'K': 'KRH', 'R': 'KRH', 'H': 'KRH',
    'M': 'MILV', 'I': 'MILV', 'L': 'MILV', 'V': 'MILV',
    'F': 'FYW', 'Y': 'FYW', 'W': 'FYW',
}
DAYHOFF_GROUPS = ['Cys', 'SGPA', 'NDEQ', 'KRH', 'MILV', 'FYW']
DAYHOFF_NAMES = {
    'Cys': 'Cys（二硫键）', 'SGPA': '小/极性（Ser/Gly/Pro/Ala/Thr）',
    'NDEQ': '酸性/酰胺（Asp/Glu/Asn/Gln）',
    'KRH': '碱性（Lys/Arg/His）',
    'MILV': '疏水（Met/Ile/Leu/Val）',
    'FYW': '芳香（Phe/Tyr/Trp）',
}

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
FAMILY = {
    'AT1G24260': 'MADS-E', 'AT2G03710': 'MADS-E', 'AT5G15800': 'MADS-E',
    'AT1G69120': 'MADS-A', 'AT5G20240': 'MADS-B', 'AT3G54340': 'MADS-B',
    'AT4G18960': 'MADS-C',
    'AT1G53230': 'TCP', 'AT1G67260': 'TCP', 'AT1G69690': 'TCP',
    'AT3G15030': 'TCP', 'AT5G08070': 'TCP', 'AT1G30210': 'TCP',
    'AT4G14560': 'Aux/IAA', 'AT5G25890': 'Aux/IAA',
    'AT1G04240': 'Aux/IAA', 'AT1G04250': 'Aux/IAA',
    'AT1G30330': 'ARF', 'AT5G37020': 'ARF', 'AT2G33860': 'ARF',
    'AT5G16560': 'KAN', 'AT1G32240': 'KAN',
    'AT2G34710': 'HD-ZIP III', 'AT1G30490': 'HD-ZIP III',
    'AT5G60690': 'HD-ZIP III', 'AT4G32880': 'HD-ZIP III',
    'AT5G53210': 'bHLH', 'AT3G06120': 'bHLH',
    'AT5G61850': '其他', 'AT2G17950': '其他', 'AT5G03840': '其他',
    'AT2G22540': '其他', 'AT2G45660': '其他', 'AT5G10140': '其他',
    'AT4G08150': '其他', 'AT4G36920': 'AP2', 'AT1G71930': 'NAC',
    'AT1G73590': '转运', 'AT3G24140': '其他',
}


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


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
        src_align = None
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            if t.get('perc_id') is None:
                continue
            by_sp[t.get('species', '')].append(
                dict(seq=t.get('align_seq', ''), perc=float(t['perc_id'])))
        if not src_align:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue
        for sp, copies in by_sp.items():
            if len(copies) < 2:
                continue
            hi = max(copies, key=lambda c: c['perc'])
            lo = min(copies, key=lambda c: c['perc'])
            if hi['perc'] - lo['perc'] < 5.0:
                continue
            hi_proj = project_to_at(hi['seq'], src_align)
            lo_proj = project_to_at(lo['seq'], src_align)
            # 逐列分析（Dayhoff 分组：AT 参考 AA 组 vs 替换后 AA 组）
            hi_cats = defaultdict(int)
            lo_cats = defaultdict(int)
            at_pos = 0
            for a, h_c, l_c in zip(src_align, hi_proj, lo_proj):
                if a == '-':
                    continue
                at_pos += 1
                da = DAYHOFF.get(a)
                if da is None:
                    continue
                # 保守份替换类型（h_c=保守份 AA，a=AT 参考 AA）
                if h_c != '-' and h_c != a:
                    dh = DAYHOFF.get(h_c)
                    if dh is not None:
                        if da == dh:
                            hi_cats[f'{da}_cons'] += 1
                        else:
                            hi_cats[f'{da}_rad'] += 1
                    else:
                        hi_cats[f'{da}_rad'] += 1  # gap→非gap 视为 radical
                # 分歧份替换类型
                if l_c != '-' and l_c != a:
                    dl = DAYHOFF.get(l_c)
                    if dl is not None:
                        if da == dl:
                            lo_cats[f'{da}_cons'] += 1
                        else:
                            lo_cats[f'{da}_rad'] += 1
                    else:
                        lo_cats[f'{da}_rad'] += 1
            # 转 Dayhoff 类别维度（阈值降到 n≥2 容纳稀有 AA）
            cat_result = {}
            for grp in DAYHOFF_GROUPS:
                cons_key = f'{grp}_cons'
                rad_key = f'{grp}_rad'
                hi_cons = hi_cats.get(cons_key, 0)
                hi_rad = hi_cats.get(rad_key, 0)
                lo_cons = lo_cats.get(cons_key, 0)
                lo_rad = lo_cats.get(rad_key, 0)
                hi_n = hi_cons + hi_rad
                lo_n = lo_cons + lo_rad
                if hi_n < 2 or lo_n < 2:
                    continue
                cat_result[grp] = dict(
                    hi_n=hi_n, hi_rad=hi_rad,
                    hi_frac=round(hi_rad / hi_n, 3),
                    lo_n=lo_n, lo_rad=lo_rad,
                    lo_frac=round(lo_rad / lo_n, 3),
                    ratio=round(lo_rad / lo_n / (hi_rad / hi_n), 3)
                    if hi_rad > 0 else None)
            if len(cat_result) >= 4:
                all_pairs.append(dict(at=at, gene=SYMBOL.get(at, at),
                                      sp=sp, cats=cat_result))

    print(f'有效对（六类≥4 类有数据）: {len(all_pairs)}')

    # 聚合六类替换增量比
    grp_pear = defaultdict(list)
    for pair in all_pairs:
        for grp, cd in pair['cats'].items():
            if cd['ratio'] is not None:
                grp_pear[grp].append(cd['ratio'])
    grp_stats = {}
    for grp, vals in grp_pear.items():
        med = float(np.median(vals))
        grp_stats[grp] = dict(n=len(vals), median_ratio=round(med, 3),
                              name=DAYHOFF_NAMES[grp])
    print('[1/3] Dayhoff 六类替换增量比（分歧/保守，>1=分歧份高）：')
    for grp in DAYHOFF_GROUPS:
        st = grp_stats.get(grp)
        if st:
            print(f"  {grp:6s} {st['name'][:20]:20s} "
                  f"n={st['n']:4d} 中位比={st['median_ratio']}")

    # j1: 至少 2 类偏离 1.0 超 30%
    deviated = sum(1 for st in grp_stats.values()
                   if abs(st['median_ratio'] - 1.0) > 0.3)
    j1 = deviated >= 2

    # j2: Cys 类比值最低
    cys_ratio = grp_stats.get('Cys', {}).get('median_ratio')
    if cys_ratio is not None:
        other = [st['median_ratio'] for g, st in grp_stats.items()
                 if g != 'Cys']
        j2 = cys_ratio == min(st['median_ratio']
                              for st in grp_stats.values()) if other else False
    else:
        j2 = False

    # j3: 家族间替换谱差异
    fam_curves = defaultdict(lambda: defaultdict(list))
    for pair in all_pairs:
        fam = FAMILY.get(pair['at'], '其他')
        for grp, cd in pair['cats'].items():
            if cd['ratio'] is not None:
                fam_curves[fam][grp].append(cd['ratio'])
    fam_means = {}
    for fam, grps in fam_curves.items():
        means = {grp: round(float(np.mean(vals)), 3)
                 for grp, vals in grps.items() if len(vals) >= 3}
        if len(means) >= 4:
            fam_means[fam] = means
    # 家族间某类别 CV>0.3
    varied_cats = 0
    for grp in DAYHOFF_GROUPS:
        vals = [fm[grp] for fm in fam_means.values() if grp in fm]
        if len(vals) >= 4:
            mn = float(np.mean(vals))
            if mn > 0:
                cv = float(np.std(vals) / mn)
                if cv > 0.3:
                    varied_cats += 1
    j3 = varied_cats >= 2

    judged = {
        'dayhoff_spectrum_uneven': dict(
            prediction='≥2 类偏离 1.0 超 30%',
            observed=f'{deviated} 类偏离', hit=bool(j1)),
        'cys_constraint': dict(prediction='Cys 类比值为六类最低',
                               observed=f'Cys ratio={cys_ratio}',
                               hit=bool(j2)),
        'family_variation': dict(
            prediction='≥2 类别的家族间 CV>0.3',
            observed=f'{varied_cats} 类别家族间变异>0.3', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-aa-spectrum' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']}")
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(date='2026-10-12',
               test='族1检32 AA 替换谱与 Dayhoff 分解',
               n_pairs=len(all_pairs),
               dayhoff_stats=grp_stats,
               family_means=fam_means,
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
