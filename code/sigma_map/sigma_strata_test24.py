#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test24.py — 族1检24：MADS 分亚类曲线（E/A/B/C 分开映射）。

数据源：检23 的 10 分箱曲线（decile_curves 未持久化→重算，逻辑同检23
②）+ FAMILY_OF 亚类映射。输出四亚类平均 10 箱曲线+域区/C 端比值。
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

try:
    from scipy import stats as sps
except ImportError:
    sps = None

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
sys.path.insert(0, _HERE)
from sigma_family5_wgd_table import WGD_AGE  # noqa: E402
from sigma_strata_test23 import FAMILY_OF  # noqa: E402

SUBCLASS_OF = {
    'AT1G24260': 'E', 'AT2G03710': 'E', 'AT5G15800': 'E',
    'AT1G69120': 'A', 'AT5G60910': 'A',
    'AT5G20240': 'B', 'AT3G54340': 'B',
    'AT4G18960': 'C',
}


def read_homology(at_id):
    p = os.path.join(CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def main():
    mads_ids = sorted(SUBCLASS_OF)
    curves_by_sub = defaultdict(list)
    pair_counts = defaultdict(int)

    for at in mads_ids:
        d = read_homology(at)
        if not d:
            continue
        src_align = None
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            perc = t.get('perc_id')
            if perc is None:
                continue
            by_sp[t.get('species', '')].append(
                dict(seq=t.get('align_seq', ''), perc=float(perc)))
        if not src_align:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue

        sub = SUBCLASS_OF[at]
        for sp, copies in by_sp.items():
            if len(copies) < 2:
                continue
            lo = min(copies, key=lambda c: c['perc'])
            proj = project_to_at(lo['seq'], src_align)
            bins = [0] * 10
            at_pos = 0
            for s_ch, a_ch in zip(proj, src_align):
                if a_ch == '-':
                    continue
                at_pos += 1
                b = min(9, at_pos * 10 // (at_len + 1))
                if s_ch != '-' and s_ch != a_ch:
                    bins[b] += 1
            curve = [b / (float(at_len) / 10.0) for b in bins]
            curves_by_sub[sub].append(curve)
            pair_counts[sub] += 1

    result = {}
    for sub in ('E', 'A', 'B', 'C'):
        curves = curves_by_sub.get(sub, [])
        if not curves:
            result[sub] = dict(n_pairs=pair_counts[sub], note='无数据')
            continue
        arr = np.array(curves)
        dom = float(arr[:, :4].mean())
        cterm = float(arr[:, 6:].mean())
        result[sub] = dict(
            n_pairs=pair_counts[sub],
            domain_mean=round(dom, 4), cterm_mean=round(cterm, 4),
            ratio=round(dom / cterm, 3) if cterm else None,
            curve=[round(x, 4) for x in arr.mean(axis=0)])

    def ratio_of(sub):
        r = result.get(sub, {}).get('ratio')
        return r if r is not None else 9.9

    j1 = result.get('E', {}).get('ratio') is not None and \
        result['E']['ratio'] < 0.7
    j2 = ratio_of('E') < ratio_of('A') < ratio_of('B')
    j3 = all(result.get(s, {}).get('domain_mean', 9) <
             result.get(s, {}).get('cterm_mean', 0)
             for s in ('E', 'A', 'B', 'C')
             if result.get(s, {}).get('domain_mean') is not None)

    judged = {
        'e_class_flat': dict(prediction='E 类域区/C端<0.7',
                             observed=f"E ratio={result.get('E', {}).get('ratio')}",
                             hit=bool(j1)),
        'gradient_EAB': dict(prediction='比值严格递增 E<A<B',
                             observed=f"E={ratio_of('E')} A={ratio_of('A')} "
                                      f"B={ratio_of('B')}",
                             hit=bool(j2)),
        'direction_all': dict(prediction='四亚类域区均低于 C 端',
                              observed={s: result[s].get('ratio')
                                        for s in result}, hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-mads-subclass' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for sub in ('E', 'A', 'B', 'C'):
        r = result[sub]
        if 'ratio' in r:
            print(f"  {sub}: n={r['n_pairs']} 域区={r['domain_mean']} "
                  f"C端={r['cterm_mean']} 比值={r['ratio']}")
        else:
            print(f"  {sub}: {r.get('note')}")
    print(f"判定: {verdict}（命中 {n_hit}/3）")

    out = dict(date='2026-10-12',
               test='族1检24 MADS 分亚类曲线',
               subclasses=result, judged=judged, verdict=verdict,
               n_hit=n_hit)
    json.dump(out, open(os.path.join(_HERE, 'sigma_strata_test24_output.json'),
                        'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(f"输出: {os.path.join(_HERE, 'sigma_strata_test24_output.json')}")


if __name__ == '__main__':
    main()
