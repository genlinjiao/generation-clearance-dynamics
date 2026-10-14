#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test29.py — 族1检29：极端对甄别（AG/豌豆+FLC/AT 交叉验证）。

从缓存提取两个极端对的全部拷贝 target_id+align_seq：
① AG/豌豆分歧份 Psat3g078440（perc 9.9）——N 端序列与 AG MADS 域比对
② FLC/AT 分歧份 AT2G26880（perc 4.3）——比对行内容检查
③ 剔除两个误归后极差中位复算
"""
import json
import os
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test29_output.json')

# AG 的 MADS 域标志性序列（来自其他三个豌豆拷贝的共同前缀）
AG_MADS_SIGNATURE = 'GRGKIEIKRIENTTNRQVTFCKRRNGLLKKAYEL'


def main():
    # ① AG/豌豆甄别
    d = json.load(open(os.path.join(
        CACHE, 'homology_AT4G18960.json'), encoding='utf-8'))
    pea_copies = []
    for h in d['data'][0]['homologies']:
        t = h['target']
        if t.get('species') == 'pisum_sativum' and \
                t.get('perc_id') is not None:
            pea_copies.append(dict(
                id=t['id'], perc=round(float(t['perc_id']), 2),
                has_mads=AG_MADS_SIGNATURE[:20] in t.get('align_seq', ''),
                head=t.get('align_seq', '')[:40]))
    print('AG/豌豆全部拷贝：')
    for c in pea_copies:
        print(f"  {c['id']:20s} perc={c['perc']:6.2f} "
              f"MADS域保留={c['has_mads']}")
    div = [c for c in pea_copies if c['perc'] < 20]
    j1 = all(not c['has_mads'] for c in div) if div else False

    # ② FLC/AT 甄别
    d = json.load(open(os.path.join(
        CACHE, 'homology_AT5G10140.json'), encoding='utf-8'))
    for h in d['data'][0]['homologies']:
        t = h['target']
        if t.get('id') == 'AT2G26880':
            al = t.get('align_seq', '')
            n_nongap = sum(1 for c in al if c != '-')
            print(f"\nFLC/AT 分歧份 AT2G26880: perc=4.35 "
                  f"非gap字符={n_nongap}/{len(al)}")
            j2 = n_nongap < 20  # 几乎全 gap=假阳性比对
            break
    else:
        j2 = False

    # ③ 剔除误归后极差中位复算
    all_pairs = []
    for fn in ('homology_AT4G18960.json', 'homology_AT5G10140.json'):
        d = json.load(open(os.path.join(CACHE, fn), encoding='utf-8'))
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            t = h['target']
            if t.get('perc_id') is None:
                continue
            # 剔除条件：AG/豌豆的 Psat3g078440 + FLC/AT 的 AT2G26880
            if t['id'] in ('Psat3g078440', 'AT2G26880'):
                continue
            by_sp[t.get('species', '')].append(float(t['perc_id']))
        for sp, percs in by_sp.items():
            if len(percs) < 2:
                continue
            all_pairs.append(max(percs) - min(percs))
    med_after = float(np.median(all_pairs))
    med_before = 3.53  # 检23 的全量中位
    j3 = med_after <= med_before
    print(f"\n剔除两个误归后极差中位: {med_after:.2f} "
          f"(剔除前全量中位 {med_before})")

    judged = {
        'ag_pea_misassigned': dict(
            prediction='AG/豌豆分歧份无 MADS 域同源（Compara 误归）',
            observed=f"perc<20 拷贝 MADS 域保留={j1}",
            hit=bool(j1)),
        'flc_at_false_positive': dict(
            prediction='FLC/AT 分歧份为比对假阳性（近全 gap）',
            observed=f'AT2G26880 非 gap 字符={n_nongap}',
            hit=bool(j2)),
        'correction_effect': dict(
            prediction='剔除后中位极差下降',
            observed=f'{med_before} → {med_after:.2f}',
            hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-screened' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']}")
    print(f"判定: {verdict}（命中 {n_hit}/3）")

    out = dict(date='2026-10-12',
               test='族1检29 极端对甄别',
               pea_copies=pea_copies,
               flc_at2g26880_nongap=n_nongap,
               median_gap_before=med_before,
               median_gap_after=round(med_after, 2),
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


from collections import defaultdict  # noqa: E402

if __name__ == '__main__':
    main()
