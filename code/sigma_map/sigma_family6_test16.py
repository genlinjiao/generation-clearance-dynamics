#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test16.py — 族6检16：短蛋白/域结构修正变量（蛋白长度×dom_ratio）。

检15 J5 遗留：WUS 反例（组织者层内最低位）的结构量化。长度变量=
检27 len_eff（28 基因）+检10-13 at_len（25 基因）混合口径。判定：
WUS 长度位次/组织者层内修正方向/全面板主变量排除/层级轴长度分层
稳健性。纯本地重分析零新查询。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test16_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test16_freeze.json')

ORGANIZER = ['WUS', 'SPCH', 'KAN1', 'PHB', 'PHV', 'REV', 'BP']
TERMINAL = ['AP1', 'AP3', 'PI', 'AG', 'SEP1', 'SEP3', 'SEP4',
            'SOC1', 'SVP', 'VND7']


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    d13 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test13_output.json'), encoding='utf-8'))
    genes = d13['panel']['genes']
    tiers = frozen.get('tier_assignment') or json.load(open(
        os.path.join(_HERE, 'sigma_family6_test15_freeze.json'),
        encoding='utf-8'))['tier_assignment']
    tier_of = {n: t for t, ns in tiers.items() for n in ns}

    # ---- 长度变量合并 ----
    # 检27 len_eff（AT 键 → 基因名）
    d27 = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test27_output.json'), encoding='utf-8'))
    p27 = d27['per_gene']
    name_of = {}
    d9 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test9_output.json'), encoding='utf-8'))
    for at, v in d9['merged'].items():
        name_of[at] = v['name']
    len_eff = {name_of[at]: d['n_in_sites'] + d['n_out_sites']
               for at, d in p27.items() if at in name_of}
    # 检10-13 at_len
    at_len = {}
    for f in ('sigma_family6_test10_output.json',
              'sigma_family6_test12_output.json',
              'sigma_family6_test13_output.json'):
        d = json.load(open(os.path.join(_HERE, f), encoding='utf-8'))
        for rows_key in ('rows', 'aba_rows', 'kinase_rows'):
            for n, r in d.get(rows_key, {}).items():
                if r.get('status') == 'ok' and r.get('at_len'):
                    at_len[n] = r['at_len']

    rows = {}
    for n, v in genes.items():
        if v['dom'] is None:
            continue
        ln = len_eff.get(n) or at_len.get(n)
        src = ('len_eff' if n in len_eff else
               'at_len' if n in at_len else None)
        if ln is None:
            continue
        rows[n] = dict(dom=v['dom'], len=ln, len_src=src,
                       tier=tier_of.get(n), fam=v['fam'])
    # J1 覆盖
    j1 = len(rows) >= 50
    print(f'J1: 长度覆盖 {len(rows)}/53 '
          f'(len_eff {sum(1 for r in rows.values() if r["len_src"]=="len_eff")}'
          f' + at_len {sum(1 for r in rows.values() if r["len_src"]=="at_len")})'
          f' -> hit={j1}')

    # ---- J2 WUS 长度位次 ----
    org_lens = sorted([(n, rows[n]['len']) for n in ORGANIZER
                       if n in rows], key=lambda x: x[1])
    wus_rank = [n for n, l in org_lens].index('WUS')
    j2 = wus_rank <= 1
    print(f'J2: 组织者层长度升序 {org_lens} -> WUS 位次 {wus_rank} '
          f'-> hit={j2}')

    # ---- J3 组织者层内 len-dom 正相关 ----
    org = [n for n in ORGANIZER if n in rows]
    res3 = sps.spearmanr([rows[n]['len'] for n in org],
                         [rows[n]['dom'] for n in org])
    j3 = bool(res3.statistic > 0)
    print(f'J3: 组织者层内 ρ(len,dom)={res3.statistic:.3f} '
          f'(n={len(org)}) -> hit={j3}')

    # ---- J4 非全局主变量 ----
    all_lens = [r['len'] for r in rows.values()]
    all_doms = [r['dom'] for r in rows.values()]
    res4 = sps.spearmanr(all_lens, all_doms)
    j4 = bool(abs(res4.statistic) < 0.4 or res4.pvalue >= 0.01)
    print(f'J4: 全面板 ρ(len,dom)={res4.statistic:.3f} '
          f'p={res4.pvalue:.4f} -> hit={j4}')

    # ---- J5 层级轴长度分层稳健 ----
    med_len = float(np.median(all_lens))
    robust = {}
    for tag, sel in (('短(len<中位)', lambda r: r['len'] < med_len),
                     ('长(len≥中位)', lambda r: r['len'] >= med_len)):
        mo = [r['dom'] for r in rows.values()
              if sel(r) and r['tier'] == 'organizer']
        mt = [r['dom'] for r in rows.values()
              if sel(r) and r['tier'] == 'terminal']
        mo_m = float(np.median(mo)) if mo else None
        mt_m = float(np.median(mt)) if mt else None
        robust[tag] = dict(organizer_median=mo_m, terminal_median=mt_m,
                           direction_ok=bool(mo_m is not None
                                             and mt_m is not None
                                             and mo_m > mt_m),
                           n_org=len(mo), n_term=len(mt))
    j5 = all(v['direction_ok'] for v in robust.values())
    print(f'J5: 长度分层 {json.dumps(robust, ensure_ascii=False)} '
          f'-> hit={j5}')

    # ---- 描述性：域覆盖率（检10-13）----
    cov_desc = []
    for n, r in rows.items():
        if r['len_src'] == 'at_len':
            dom_res = None
            for f, key in (('sigma_family6_test10_output.json', 'rows'),
                           ('sigma_family6_test12_output.json', 'aba_rows'),
                           ('sigma_family6_test13_output.json',
                            'kinase_rows')):
                d = json.load(open(os.path.join(_HERE, f),
                                   encoding='utf-8'))
                rr = d.get(key, {}).get(n)
                if rr and rr.get('status') == 'ok' and rr.get('dom_res'):
                    dom_res = rr['dom_res']
                    break
            if dom_res:
                cov_desc.append(dict(name=n, cov=round(dom_res / r['len'], 3),
                                     dom=r['dom']))

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-len-modifier ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检16 短蛋白/域结构修正变量——蛋白长度×dom_ratio',
        rows=rows, n=len(rows),
        organizer_len_sorted=org_lens, wus_rank=wus_rank,
        organizer_corr=dict(rho=round(float(res3.statistic), 3),
                            n=len(org)),
        panel_corr=dict(rho=round(float(res4.statistic), 3),
                        p=round(float(res4.pvalue), 4)),
        length_stratified=robust, median_len=med_len,
        cov_descriptive=cov_desc,
        judged=dict(
            J1_len_coverage=dict(
                pred=frozen['pre_registered']['J1_len_coverage']['prediction'],
                observed=f'{len(rows)}/53', hit=bool(j1)),
            J2_wus_shortest=dict(
                pred=frozen['pre_registered']['J2_wus_shortest']['prediction'],
                observed=dict(sorted_lens=org_lens, wus_rank=wus_rank),
                hit=bool(j2)),
            J3_organizer_corr=dict(
                pred=frozen['pre_registered']['J3_organizer_len_dom']['prediction'],
                observed=dict(rho=round(float(res3.statistic), 3)),
                hit=bool(j3)),
            J4_not_global=dict(
                pred=frozen['pre_registered']['J4_not_global']['prediction'],
                observed=dict(rho=round(float(res4.statistic), 3),
                              p=round(float(res4.pvalue), 4)),
                hit=bool(j4)),
            J5_tier_robust=dict(
                pred=frozen['pre_registered']['J5_tier_robust']['prediction'],
                observed=robust, hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
