#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test9.py — 族6检9：多维 D 精化原型（域比值+CV_in 二维+回顾性 CAM 检验）。

数据源：检25 域比值（per_gene_ratios）、检27 CV_in（per_gene）、
检18 tandem_frac（gene_frac）。三源按 AT ID 合并。
"""
import json
import os
import re

import numpy as np

try:
    from scipy import stats as sps
except ImportError:
    sps = None

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test9_output.json')

# AT ID → 基因名（对齐检18 gene_frac 键）
AT2NAME = {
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
# 检7 burden=1 组文献标签（从族6密度地图 28 章：密/中/疏——
# 这里用检23/24 覆盖的基因子集；CAM 原型基因不在 40 缓存内，
# 用域比值/CV 的间接代理：CAM 对应基因未测——回顾性检验改为
# "burden=1 组内（高 tandem_frac 家族）的二维散布是否揭示子结构"）
BURDEN1_GENES = None  # 从检18 gene_frac 高段近似（tandem_frac>0.15）


def main():
    d18 = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test18_output.json'), encoding='utf-8'))
    d25 = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test25_output.json'), encoding='utf-8'))
    d27 = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test27_output.json'), encoding='utf-8'))
    gene_frac = d18['gene_frac']
    ratios = d25['per_gene_ratios']   # 'FAM/ATID' → [ratios]
    cv27 = d27['per_gene']            # ATID → stats

    # 合并：AT ID → (tandem_frac, dom_ratio_med, cv_in)
    merged = {}
    # 反转映射：基因名 → AT ID
    name2at = {v: k for k, v in AT2NAME.items()}
    for k, rs in ratios.items():
        # 键格式 '家族/基因名'（如 MADS-E/SEP1）——基因名反查 AT ID
        sym = k.rsplit('/', 1)[-1]
        at = name2at.get(sym)
        if at is None:
            m = re.search(r'(AT[1-5]G\d{5})$', k)
            at = m.group(1) if m else None
        fam = k.rsplit('/', 1)[0]
        if at is None or at not in cv27:
            continue
        name = AT2NAME.get(at, at)
        tf = gene_frac.get(name)
        if tf is None:
            continue
        merged[at] = dict(
            name=name, fam=fam,
            tandem_frac=gene_frac[name],
            dom_ratio=float(np.median(rs)),
            cv_in=cv27[at]['cv_in'])
    print(f'三源合并: {len(merged)} 基因')

    # j1 覆盖
    j1 = len(merged) >= 15

    # j2 正交性：两新维度 vs tandem_frac 的 Spearman
    tfs = [v['tandem_frac'] for v in merged.values()]
    drs = [v['dom_ratio'] for v in merged.values()]
    cvs = [v['cv_in'] for v in merged.values()]
    if sps:
        r1 = sps.spearmanr(tfs, drs).correlation
        r2 = sps.spearmanr(tfs, cvs).correlation
    else:
        r1 = float(np.corrcoef(tfs, drs)[0, 1])
        r2 = float(np.corrcoef(tfs, cvs)[0, 1])
    ortho = abs(r1) < 0.5 and abs(r2) < 0.5

    # j3 CAM 分离（代理检验）：burden=1 组（tandem_frac>0.15）内的
    # 二维散布是否揭示子结构——域比值/CV 的组内四分位分析+
    # 与 MADS-E（文献密、burden=1）的对照
    b1 = {at: v for at, v in merged.items() if v['tandem_frac'] > 0.15}
    sep_detail = {}
    for at, v in sorted(b1.items(), key=lambda x: -x[1]['dom_ratio']):
        sep_detail[at] = dict(
            name=v['name'], fam=v['fam'],
            dom_ratio=round(v['dom_ratio'], 3),
            cv_in=round(v['cv_in'], 3), tandem=round(v['tandem_frac'], 3))
    # 子结构检验：组内 dom_ratio 的离散度（CV）
    b1_dr = [v['dom_ratio'] for v in b1.values()]
    substructure = (float(np.std(b1_dr) / np.mean(b1_dr))
                    if b1_dr and np.mean(b1_dr) else 0)
    # 文献密章对照：MADS-E（文献密）若 dom_ratio 显著低于组均值，
    # 说明"密锚点=域内强约束"的多维信号存在
    e_genes = {at: v for at, v in merged.items()
               if v['fam'] == 'MADS-E'}
    e_dr = [v['dom_ratio'] for v in e_genes.values()]
    e_med = float(np.median(e_dr)) if e_dr else None
    g_med = float(np.median(b1_dr)) if b1_dr else None
    e_separated = e_med is not None and g_med is not None and \
        e_med < g_med
    j3 = substructure > 0.3 and e_separated

    judged = {
        'coverage': dict(prediction='≥15 基因三源合并',
                         observed=f'{len(merged)}', hit=bool(j1)),
        'orthogonality': dict(prediction='|ρ(tandem,域比值)|<0.5 且 '
                              '|ρ(tandem,CV_in)|<0.5',
                              observed=f'ρ1={r1:.3f} ρ2={r2:.3f}',
                              hit=bool(ortho)),
        'cam_separation': dict(
            prediction='burden=1 组内二维散布有子结构+MADS-E（文献密）'
                       '域比值低于组中位',
            observed=f'substructure_CV={substructure:.3f} '
                     f'E_med={e_med:.3f} vs group_med={g_med:.3f} '
                     f'({len(e_genes)} E 基因)',
            hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-multidim-prototype' if (j1 and j3)
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} | {str(v['observed'])[:110]}")
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(date='2026-10-12',
               test='族6检9 多维 D 精化原型',
               n_merged=len(merged),
               merged=merged,
               ortho_r1=round(r1, 3), ortho_r2=round(r2, 3),
               b1_substructure_cv=round(substructure, 3),
               mads_e_median=round(e_med, 3) if e_med else None,
               group_median=round(g_med, 3) if g_med else None,
               burden1_detail=sep_detail,
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
