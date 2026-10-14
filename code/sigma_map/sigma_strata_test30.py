#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test30.py — 族1检30：AG/豌豆误归剔除后串联桶修正重算。

检29 确认 AG/豌豆 perc 9.94 拷贝（Psat3g078440）为 Compara 误归非真
AG 旁系。本检把它从串联桶剔除后重算 AG 的 tandem_frac（串联桶占比）
与四桶分解，验证误归剔除对 AG 参数的影响。
"""
import json
import os
from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test30_output.json')
sys_path = os.path.join(_HERE)
import sys  # noqa: E402
sys.path.insert(0, sys_path)
from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

MISASSIGNED = {'Psat3g078440'}  # 检29 确认的误归拷贝


def main():
    d = json.load(open(os.path.join(
        CACHE, 'homology_AT4G18960.json'), encoding='utf-8'))
    by_sp = defaultdict(list)
    for h in d['data'][0]['homologies']:
        t = h['target']
        if t.get('perc_id') is None:
            continue
        sp = t.get('species', '')
        gid = t['id']
        percs = float(t['perc_id'])
        by_sp[sp].append(dict(id=gid, perc=percs))

    # 剔除前 vs 剔除后的 AG 串联桶
    for label, excluded in (('剔除前', set()), ('剔除后', MISASSIGNED)):
        tandem = {}
        for sp, copies in sorted(by_sp.items()):
            eff = [c['perc'] for c in copies
                   if c['id'] not in excluded]
            age = WGD_AGE.get(sp, 999)
            if age > 70 and len(eff) >= 2:
                tandem[sp] = len(eff)
        print(f'{label}: AG 串联桶 {len(tandem)} 物种 '
              f'(含豌豆={"pisum_sativum" in tandem})')
        if 'pisum_sativum' in tandem:
            print(f'  豌豆拷贝: {tandem["pisum_sativum"]}')
        else:
            # 豌豆剔除后是否退出串联桶
            pea_eff = [c['perc'] for c in by_sp.get('pisum_sativum', [])
                       if c['id'] not in excluded]
            print(f'  豌豆剔除后有效拷贝: {len(pea_eff)} '
                  f'（<2 则退出串联桶）')

    # 定量：豌豆在四桶的位置变化
    pea_before = [c['perc'] for c in by_sp.get('pisum_sativum', [])]
    pea_after = [c['perc'] for c in by_sp.get('pisum_sativum', [])
                 if c['id'] not in MISASSIGNED]
    print(f'\n豌豆剔除前: {len(pea_before)} 拷贝 perc={pea_before}')
    print(f'豌豆剔除后: {len(pea_after)} 拷贝 perc={pea_after}')

    # 四桶归属
    age_pea = WGD_AGE.get('pisum_sativum', 999)
    for lbl, arr in (('剔除前', pea_before), ('剔除后', pea_after)):
        if age_pea <= 35:
            bucket = 'poly'
        elif age_pea <= 70:
            bucket = 'ancient'
        elif len(arr) >= 2:
            bucket = 'tandem'
        else:
            bucket = 'baseline'
        print(f'  {lbl} 桶归属: {bucket}（n={len(arr)}）')

    # 全家族串联桶影响（AG 一个基因剔除一个拷贝对全桶的影响微小，
    # 但 AG 自身的 tandem_frac 变化可量化）
    tandem_frac_before = 1 if 'pisum_sativum' in [
        s for s in by_sp
        if WGD_AGE.get(s, 999) > 70 and
        len([c for c in by_sp[s]
             if c['id'] not in MISASSIGNED]) >= 2] else 0

    out = dict(
        date='2026-10-12',
        test='族1检30 AG/豌豆误归剔除后串联桶修正',
        pea_before=dict(n=len(pea_before), percs=pea_before),
        pea_after=dict(n=len(pea_after), percs=pea_after),
        bucket_before='tandem' if len(pea_before) >= 2 else 'baseline',
        bucket_after='tandem' if len(pea_after) >= 2 else 'baseline',
        misassigned_removed=list(MISASSIGNED),
        verdict='CORRECTED')
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()