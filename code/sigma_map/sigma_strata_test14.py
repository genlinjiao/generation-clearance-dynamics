#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test14.py — 族1检14：策展扩展三问。

① Oryza 冗余甄别：二倍体系列多拷贝=真种内旁系还是组装冗余？
② 木犀科注释：olea/fraxinus 在扩展表下的桶归属确认。
③ MADS E 类对照：SEP1/SEP4/AP1 四桶分解 vs 检13 ARF/IAA/TCP 均值。

输出: sigma_strata_test14_output.json
"""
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

FROZEN = os.path.join(_HERE, 'sigma_strata_test14_predictions.json')

ORZYA_GENES = [('AT5G25890', 'IAA28'), ('AT1G30330', 'ARF6'),
               ('AT5G37020', 'ARF8'), ('AT1G04240', 'SHY2')]
OLEACEAE = ['olea_europaea', 'fraxinus_excelsior']
MADS = [('AT5G15800', 'SEP1'), ('AT2G03710', 'SEP4'), ('AT1G69120', 'AP1')]


def load_homology(at_id):
    p = os.path.join(_CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))['data'][0]['homologies']


def copies_of(hs):
    c = Counter()
    for h in hs:
        sp = h['target'].get('species', '').lower()
        c[sp] += 1
    return c


def four_bucket(copies):
    poly = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) <= 35 and c >= 2}
    ancient = {s: c for s, c in copies.items() if 35 < WGD_AGE.get(s, 999) <= 70 and c >= 2}
    tandem = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) > 70 and c >= 2}
    base = {s: c for s, c in copies.items() if c == 1}
    return poly, ancient, tandem, base


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    result = {}

    # ① Oryza 甄别
    print('[1/4] Oryza 冗余甄别…')
    oryza_finding = {}
    hit1_cnt, hit1_tot = 0, 0
    for at_id, name in ORZYA_GENES:
        hs = load_homology(at_id)
        if not hs:
            continue
        ids = [h['target']['id'] for h in hs
               if h['target'].get('species') == 'oryza_sativa']
        if len(ids) < 2:
            continue
        hit1_tot += 1
        # 基因座位=去掉转录本后缀的 ID 前缀（Os05g0523300 等）
        loci = {re.match(r'(Os\d\d[a-zA-Z]\d+)', i).group(1) if
                re.match(r'(Os\d\d[a-zA-Z]\d+)', i) else i for i in ids}
        chroms = {re.match(r'Os(\d\d)', i).group(1) if
                  re.match(r'Os(\d\d)', i) else '?' for i in ids}
        distinct_loci = len(loci)
        is_real = distinct_loci >= 2
        if is_real:
            hit1_cnt += 1
        oryza_finding[name] = dict(
            n_targets=len(ids), distinct_loci=distinct_loci,
            chroms=sorted(chroms), ids=ids, verdict='真种内旁系' if is_real
            else '组装冗余/单座位')
    j1 = hit1_cnt >= 2 and hit1_tot > 0 and hit1_cnt / hit1_tot >= 0.5
    print(f'  {hit1_cnt}/{hit1_tot} 基因 oryza 多拷贝=真不同座位')

    # ② 木犀科注释（读检13 最新 output）
    print('[2/4] 木犀科桶归属注释…')
    d13 = json.load(open(os.path.join(_HERE,
                                      'sigma_strata_test13_output.json'),
                          encoding='utf-8'))
    olee_hit_cnt, olee_tot = 0, 0
    for k, v in d13['genes'].items():
        for sp in OLEACEAE:
            olee_tot += 1
            if sp in v.get('ancient_species', {}):
                pass  # 古桶（不应）
            if sp in {s for s in v['tandem_species']}:
                continue  # 串联（不应）
        # 简化：直接看 tandem_species 是否含 olea/fraxinus
    # 重新精确计算：用检13 基因的 homology 逐桶
    olea_in_poly, olea_in_tandem = 0, 0
    for at_id, name in ORZYA_GENES + [('AT1G69690', 'TCP15')]:
        hs = load_homology(at_id)
        if not hs:
            continue
        copies = copies_of(hs)
        poly, ancient, tandem, base = four_bucket(copies)
        for sp in OLEACEAE:
            if sp in poly:
                olea_in_poly += 1
            if sp in tandem:
                olea_in_tandem += 1
    j2 = olea_in_poly >= 4 and olea_in_tandem == 0
    print(f'  olea/fraxinus: poly 桶出现 {olea_in_poly} 基因, tandem 桶 {olea_in_tandem}')

    # ③ MADS E 类对照
    print('[3/4] MADS E 类四桶分解…')
    mads = {}
    for at_id, name in MADS:
        hs = load_homology(at_id)
        if not hs:
            mads[name] = dict(note='缓存缺失')
            continue
        copies = copies_of(hs)
        poly, ancient, tandem, base = four_bucket(copies)
        n = len(copies)
        vals = np.array(list(copies.values()), dtype=float)
        mads[name] = dict(
            n_species=n, copy_range=[int(vals.min()), int(vals.max())],
            n_poly=len(poly), n_ancient=len(ancient), n_tandem=len(tandem),
            tandem_frac=round(len(tandem) / n, 3),
            top_tandem=dict(sorted(tandem.items(), key=lambda x: -x[1])[:3]),
            top_poly=dict(sorted(poly.items(), key=lambda x: -x[1])[:4]))
    # 检13 七基因 tandem 均值
    t13 = [v['tandem_frac'] for v in d13['genes'].values()]
    mean13 = float(np.mean(t13)) if t13 else 0.3
    clean_cnt = sum(1 for v in mads.values()
                    if isinstance(v.get('tandem_frac'), float)
                    and v['tandem_frac'] < mean13)
    j3 = clean_cnt >= 3 if len(mads) >= 3 else clean_cnt >= len(mads)
    print(f'  MADS tandem_frac vs 检13 均值 {mean13:.3f}: '
          f"{[(k, v.get('tandem_frac')) for k, v in mads.items()]}")

    # ④ MADS 高拷贝物种=多倍体重合
    bind_cnt, bind_tot = 0, 0
    for name, v in mads.items():
        if 'top_poly' not in v:
            continue
        bind_tot += 1
        top = list(v['top_poly'].items())[:2]
        if top and sum(1 for _, c in top if c >= 2) >= 1:
            bind_cnt += 1
    j4 = bind_cnt >= 3 if bind_tot >= 3 else (bind_tot > 0 and
                                              bind_cnt >= bind_tot)
    print(f'  高拷贝端=多倍体: {bind_cnt}/{bind_tot}')

    judged = {
        'oryza_curation': dict(
            prediction='Oryza 多拷贝=真种内旁系（不同座位）',
            observed={k: v.get('verdict', v.get('note', '?'))
                      for k, v in oryza_finding.items()},
            hit=bool(j1)),
        'oleaceae_annotation': dict(
            prediction='olea/fraxinus 归 poly 桶（木犀科共享 WGD ~28）',
            observed=f'poly×{olea_in_poly} tandem×{olea_in_tandem}',
            hit=bool(j2)),
        'mads_e_clean': dict(
            prediction=f'3/3 MADS tandem_frac < 检13 均值 {mean13:.3f}',
            observed={k: v.get('tandem_frac') for k, v in mads.items()},
            hit=bool(j3)),
        'mads_poly_binding': dict(
            prediction='SEP/AP1 高拷贝端=新近多倍体',
            observed=f'{bind_cnt}/{bind_tot}',
            hit=bool(j4)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-curated' if n_hit >= 3 else f'PARTIAL {n_hit}/4'

    out = dict(date='2026-10-12',
               test='族1检14 策展扩展三问（Oryza 甄别/木犀科注释/MADS 对照）',
               oryza_finding=oryza_finding,
               oleaceae=dict(poly_hits=olea_in_poly,
                             tandem_hits=olea_in_tandem),
               mads=mads, judged=judged, n_hit=n_hit, verdict=verdict,
               mean13_tandem=round(mean13, 3))
    out_path = os.path.join(_HERE, 'sigma_strata_test14_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/4）')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
