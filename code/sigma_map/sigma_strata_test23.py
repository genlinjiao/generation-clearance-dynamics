#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test23.py — 族1检23：非对称保留速率量化+10分箱域映射细化。

数据源：cache_homology 40 基因缓存（同检19/20/21，无新提取）。
两问：
① 速率量化——保守份（max perc）vs 分歧份（min perc）的 perc 分布对比
② 域映射细化——列级差异按 10 分箱密度曲线（检21 的 4 箱细化），
   全体+分家族（MADS/TCP/Aux-IAA/ARF/HD-ZIP III/bHLH 级联/其他）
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
sys.path.insert(0, os.path.join(_HERE))
from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

# 家族分组（AT ID → 家族标签）
FAMILY_OF = {
    'AT1G24260': 'MADS-E', 'AT2G03710': 'MADS-E', 'AT5G15800': 'MADS-E',
    'AT1G69120': 'MADS-A', 'AT5G20240': 'MADS-B', 'AT4G18960': 'MADS-C',
    'AT3G54340': 'MADS-B', 'AT5G60910': 'MADS-A-SRC',
    'AT1G53230': 'TCP', 'AT1G67260': 'TCP', 'AT1G69690': 'TCP',
    'AT3G15030': 'TCP', 'AT5G08070': 'TCP', 'AT1G30210': 'TCP',
    'AT4G14560': 'Aux/IAA', 'AT5G25890': 'Aux/IAA',
    'AT1G04240': 'Aux/IAA', 'AT1G04250': 'Aux/IAA',
    'AT1G30330': 'ARF', 'AT5G37020': 'ARF', 'AT2G33860': 'ARF',
    'AT5G16560': 'KAN', 'AT1G32240': 'KAN',
    'AT2G34710': 'HD-ZIP III', 'AT1G30490': 'HD-ZIP III',
    'AT5G60690': 'HD-ZIP III', 'AT4G32880': 'HD-ZIP III',
    'AT5G53210': 'bHLH 级联', 'AT3G06120': 'bHLH 级联',
    'AT5G61850': '其他 TF', 'AT2G17950': '其他 TF',
    'AT5G03840': '其他 TF', 'AT2G22540': '其他 TF',
    'AT2G45660': '其他 TF', 'AT5G10140': '其他 TF',
    'AT4G08150': '其他 TF', 'AT4G36920': 'AP2',
    'AT1G71930': 'NAC', 'AT1G73590': '转运',
    'AT3G24140': '其他',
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
    ids = [f.split('homology_')[1].split('.')[0]
           for f in os.listdir(CACHE) if f.startswith('homology_AT')]
    pairs_rate = []       # (at_id, sp, perc_max, perc_min, gap)
    decile_curves = defaultdict(list)   # at_id → [10 densities]
    mads_curves = []

    for at in sorted(ids):
        d = read_homology(at)
        if not d:
            continue
        by_sp = defaultdict(list)
        src_align = None
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            sp = t.get('species', '')
            perc = t.get('perc_id')
            if perc is None:
                continue
            by_sp[sp].append(dict(
                id=t['id'], perc=float(perc),
                seq=t.get('align_seq', '')))
        if src_align is None:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue

        for sp, copies in by_sp.items():
            if len(copies) < 2:
                continue
            percs = [c['perc'] for c in copies]
            hi = max(copies, key=lambda c: c['perc'])
            lo = min(copies, key=lambda c: c['perc'])
            pairs_rate.append(dict(
                at=at, sp=sp, perc_hi=hi['perc'], perc_lo=lo['perc'],
                gap=hi['perc'] - lo['perc'],
                n=len(copies)))
            # ② 10 分箱（分歧份 vs AT 参照列）
            proj = project_to_at(lo['seq'], src_align)
            # 逐列差异（保守列=非 gap 且字符相同；AT 列取 src_align 非 gap）
            at_chars = src_align
            bins = [0] * 10
            at_pos = 0
            n_at = at_len
            for k, (s_ch, a_ch) in enumerate(zip(proj, at_chars)):
                if a_ch == '-':
                    continue
                at_pos += 1
                b = min(9, at_pos * 10 // (n_at + 1))
                if s_ch != '-' and s_ch != a_ch:
                    bins[b] += 1
            n_at_f = float(n_at)
            curve = [b / (n_at_f / 10.0) for b in bins]
            decile_curves[at].append(curve)
            fam = FAMILY_OF.get(at, '其他')
            if fam.startswith('MADS') or at in ('AT1G69120',):
                mads_curves.append(curve)

    # ① 速率量化
    hi_all = [p['perc_hi'] for p in pairs_rate]
    lo_all = [p['perc_lo'] for p in pairs_rate]
    gaps = [p['gap'] for p in pairs_rate]
    med_hi = float(np.median(hi_all))
    med_lo = float(np.median(lo_all))
    med_gap = float(np.median(gaps))
    j1 = (med_hi - med_lo) >= 5.0

    # ② 10 箱单调性（Spearman(位置, 密度)>0）
    mono = []
    for at, curves in decile_curves.items():
        for cur in curves:
            if sps:
                r = sps.spearmanr(range(10), cur).correlation
            else:
                r = float(np.corrcoef(range(10), cur)[0, 1])
            mono.append(r > 0)
    p_mono = sum(mono) / len(mono) if mono else 0
    j2 = p_mono >= 0.6

    # ③ MADS 域区平缓
    if mads_curves:
        arr = np.array(mads_curves)
        dom = arr[:, :4].mean()
        cterm = arr[:, 6:].mean()
        mads_flat = dom < cterm * 0.7
    else:
        dom = cterm = None
        mads_flat = False
    j3 = bool(mads_flat)

    judged = {
        'rate_gap': dict(prediction='保守份中位-分歧份中位≥5pp',
                         observed=f'{med_hi:.2f} vs {med_lo:.2f} '
                                  f'(gap={med_hi-med_lo:.2f})',
                         hit=bool(j1)),
        'decile_monotonic': dict(
            prediction='10箱曲线近单调（N低C高）≥60% 对',
            observed=f'{p_mono:.1%}', hit=bool(j2)),
        'mads_domain_flat': dict(
            prediction='MADS 族 0-40% 密度 < 60-100% ×0.7',
            observed=f'domain={dom:.3f} C-term={cterm:.3f}',
            hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-rate-domain' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    print(f'配对总数: {len(pairs_rate)}')
    print(f'保守份中位 perc: {med_hi:.2f} | 分歧份: {med_lo:.2f} '
          f'| 极差中位: {med_gap:.2f}')
    print(f'10箱单调占比: {p_mono:.1%}')
    if mads_curves:
        print(f'MADS 族均曲线 0-40%: {dom:.3f} vs 60-100%: {cterm:.3f}')
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(
        date='2026-10-12',
        test='族1检23 非对称保留速率量化+10分箱域映射细化',
        n_pairs=len(pairs_rate),
        median_perc_conserved=round(med_hi, 2),
        median_perc_diverged=round(med_lo, 2),
        median_gap=round(med_gap, 2),
        p_decile_monotonic=round(p_mono, 3),
        mads_domain_mean=round(dom, 4) if dom else None,
        mads_cterm_mean=round(cterm, 4) if cterm else None,
        judged=judged, verdict=verdict)
    json.dump(out, open(os.path.join(_HERE, 'sigma_strata_test23_output.json'),
                        'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(f'输出: {os.path.join(_HERE, "sigma_strata_test23_output.json")}')


if __name__ == '__main__':
    main()
