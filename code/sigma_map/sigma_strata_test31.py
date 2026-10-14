#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test31.py — 族1检31：radical/conservative 替换比（dN/dS 蛋白级代理）。

Dayhoff 六类分组把每个氨基酸错配分为 conservative（同类）/radical（异类）。
对每对显著非对称对（poly 桶极差≥5pp）分别算保守份与分歧份的 radical 占比。
分歧份 radical 占比更高=正向选择信号；相近=中性松弛。
"""
import json
import os
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test31_output.json')

# Dayhoff 六类氨基酸分组
DAYHOFF = {
    'C': 0,           # Cys
    'S': 1, 'T': 1, 'P': 1, 'A': 1, 'G': 1,  # Ser/Thr/Pro/Ala/Gly
    'N': 2, 'D': 2, 'E': 2, 'Q': 2,           # Asn/Asp/Glu/Gln
    'K': 3, 'R': 3, 'H': 3,                    # Lys/Arg/His
    'M': 4, 'I': 4, 'L': 4, 'V': 4,           # Met/Ile/Leu/Val
    'F': 5, 'Y': 5, 'W': 5,                    # Phe/Tyr/Trp
}


def read_homology(at_id):
    p = os.path.join(CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def sub_type(a, b):
    """Dayhoff 分类：同=identical，同组=conservative，异组=radical。"""
    ca, cb = DAYHOFF.get(a), DAYHOFF.get(b)
    if ca is None or cb is None:
        return 'unknown'
    if a == b:
        return 'identical'
    return 'conservative' if ca == cb else 'radical'


def analyze_pair(src_align, hi_seq, lo_seq, at_len):
    """对一对 hi/lo 拷贝，分析各自 vs AT 的替换类型。"""
    hi_proj = project_to_at(hi_seq, src_align)
    lo_proj = project_to_at(lo_seq, src_align)
    result = {}
    for label, proj in (('conserved', hi_proj), ('diverged', lo_proj)):
        rad = cons = ident = gap = 0
        for a, b in zip(src_align, proj):
            if a == '-':
                continue
            if b == '-':
                gap += 1
                continue
            st = sub_type(a, b)
            if st == 'radical':
                rad += 1
            elif st == 'conservative':
                cons += 1
            else:
                ident += 1
        n_subs = rad + cons
        result[label] = dict(
            n_subs=n_subs, radical=rad, conservative=cons,
            radical_frac=round(rad / n_subs, 3) if n_subs else None,
            gap=gap)
    return result


def main():
    ids = sorted({f.split('homology_')[1].split('.')[0]
                  for f in os.listdir(CACHE)
                  if f.startswith('homology_AT')})
    all_results = []
    for at in ids:
        d = read_homology(at)
        if not d:
            continue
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
            gap_pp = hi['perc'] - lo['perc']
            if gap_pp < 5.0:
                continue
            res = analyze_pair(src_align, hi['seq'], lo['seq'], at_len)
            if res['conserved']['n_subs'] < 10 or \
                    res['diverged']['n_subs'] < 10:
                continue
            rad_diff = (res['diverged']['radical_frac'] -
                        res['conserved']['radical_frac'])
            all_results.append(dict(
                at=at, sp=sp,
                cons_rf=res['conserved']['radical_frac'],
                div_rf=res['diverged']['radical_frac'],
                rad_diff=round(rad_diff, 3),
                div_gap=res['diverged']['gap'],
                div_subs=res['diverged']['n_subs']))

    print(f'显著非对称对（有效）: {len(all_results)}')

    # j1: 分歧份 radical 占比>保守份
    div_higher = sum(1 for r in all_results if r['rad_diff'] > 0)
    p1 = div_higher / len(all_results) if all_results else 0
    j1 = p1 >= 0.6
    med_diff = float(np.median([r['rad_diff'] for r in all_results])) \
        if all_results else 0

    # j2: gap<20% 子集内 radical 差仍>0
    low_gap = [r for r in all_results
               if r['div_gap'] / max(r['div_subs'], 1) < 0.2]
    div_higher_lg = sum(1 for r in low_gap if r['rad_diff'] > 0)
    p2 = div_higher_lg / len(low_gap) if low_gap else 0
    j2 = p2 >= 0.6

    # j3: 跨家族
    fam_higher = defaultdict(lambda: [0, 0])
    for r in all_results:
        fam = r['at']  # 用 AT ID 做家族代理太细——用 gene symbol
        pass
    # 用 per-gene 的 radical_diff 均值>0 的基因数
    gene_diff = defaultdict(list)
    for r in all_results:
        gene_diff[r['at']].append(r['rad_diff'])
    fam_positive = sum(1 for g, diffs in gene_diff.items()
                       if np.mean(diffs) > 0)
    n_fam = len(gene_diff)
    j3 = fam_positive >= 10

    judged = {
        'diverged_radical_higher': dict(
            prediction='分歧份 radical 占比>保守份 ≥60% 对',
            observed=f'{div_higher}/{len(all_results)}={p1:.1%} '
                     f'(中位差={med_diff:.3f})', hit=bool(j1)),
        'low_gap_subset': dict(
            prediction='gap<20% 子集 radical 差>0 ≥60%',
            observed=f'{div_higher_lg}/{len(low_gap)}={p2:.1%}',
            hit=bool(j2)),
        'family_consistency': dict(
            prediction='radical 差>0 的基因≥10',
            observed=f'{fam_positive}/{n_fam}', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-dnds-proxy' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} | {str(v['observed'])[:100]}")
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(date='2026-10-12',
               test='族1检31 radical/conservative 替换比（dN/dS 蛋白级代理）',
               n_pairs=len(all_results),
               p_div_radical_higher=round(p1, 3),
               median_rad_diff=round(med_diff, 3),
               p_low_gap=round(p2, 3),
               n_fam_positive=fam_positive, n_fam_total=n_fam,
               results=all_results[:50],
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


from collections import defaultdict  # noqa: E402

if __name__ == '__main__':
    main()
