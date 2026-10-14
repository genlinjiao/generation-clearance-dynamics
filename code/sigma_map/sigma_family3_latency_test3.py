#!/usr/bin/env python3
"""sigma_family3_latency_test3.py — 六族纲领·族3检3：属内定年版（先行性第二层）。

零新数据：Results_Oct11 OG 表内 Prunus×4（PPER/PAVIUM/PDULCIS/PMUME）、
Malus×2、Pyrus×2、Rosa×2、Fragaria×1 的锚点家族拷贝模式。

检前预登记：
  - 属内层级：4 种共享升高（全部 ≥2 拷贝）= 属冠群之前（Prunus crown 文献
    级 ~16 Mya）的属内潜行；2-3 种共享 = 组级（~5-10 Mya）；单种 = 种分化后；
  - 判定：有升高的（锚点×属）格中，"4 种共享"占比 ≥2/3 → 属内先行性确认
    （PASS-dated-internal）；单种私有占多数 → 同时/滞后（精化）。
  - Malus/Pyrus/Rosa（2 种）：两属共享=分化前；单种=种后（分别计数）。

诚实边界：属冠群年代为文献级（Prunus ~16 Mya）；OG 计数 L4 代理；
Prunus 组级（sect. Amygdalus 等）定年未细分（以 2-3 种共享合并记录）。

输出: sigma_family3_latency_test3_output.json
"""
import json
import os

from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = '/tmp/orthofinder_rosaceae/OrthoFinder/Results_Oct11'

ANCHORS = {  # AGI → 符号（ledger 已验证 ID）
    'AT3G54340': 'AP3', 'AT4G18960': 'AG', 'AT1G69120': 'AP1',
    'AT5G20240': 'PI', 'AT5G60910': 'FUL', 'AT1G24260': 'SEP3',
    'AT5G10140': 'FLC', 'AT1G62360': 'STM', 'AT4G08150': 'BP',
    'AT5G61850': 'LFY',
}
PRUNUS = ['PPER', 'PAVIUM', 'PDULCIS', 'PMUME']
GENUS2SP = {
    'prunus': PRUNUS,
    'malus': ['MDOM', 'MSYL'],
    'pyrus': ['PCOMM', 'PBRET'],
    'rosa': ['RCHIN', 'RRUGO'],
    'fragaria': ['FRVE'],
}
GENUS_CROWN = {'prunus': '~16 Mya（文献级）', 'malus': '~20 Mya 属对分化（文献级）',
               'pyrus': '~20 Mya 属对分化（文献级）', 'rosa': '~30 Mya（文献级）'}


def main():
    tsv = os.path.join(RESULTS, 'Orthogroups', 'Orthogroups.tsv')
    header = open(tsv, encoding='utf-8').readline().rstrip('\n').split('\t')
    sp_by_col = {i: os.path.splitext(os.path.basename(h))[0]
                 for i, h in enumerate(header[1:], start=1)}

    anchor_og = {}
    og_members = {}
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split(':')[-1].split('.')[0]
                if sp == 'AT' and bare in ANCHORS:
                    anchor_og.setdefault(ANCHORS[bare], og)
        # 成员表只存锚点 OG
    # 第二遍：锚点 OG 的属内成员
    anchor_ogs = set(anchor_og.values())
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        if og not in anchor_ogs:
            continue
        m = og_members.setdefault(og, {})
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split(':')[-1].split('.')[0]
                m.setdefault(sp, []).append(bare)

    results = []
    counts = {'shared_all': 0, 'shared_partial': 0, 'single_species': 0,
              'no_elevation': 0}
    for gname, sps in GENUS2SP.items():
        for at_id, sym in ANCHORS.items():
            og = anchor_og.get(sym)
            if not og:
                continue
            m = og_members[og]
            cvecs = {s: len(m.get(s, [])) for s in sps}
            vals = list(cvecs.values())
            elevated = sum(1 for v in vals if v >= 2)
            if elevated == len(sps):
                lvl, hit = 'shared_all', True
            elif elevated >= 2:
                lvl, hit = 'shared_partial', False
            elif elevated == 1:
                lvl, hit = 'single_species', False
            else:
                lvl, hit = 'no_elevation', False
            counts[lvl] += 1
            results.append(dict(genus=gname, anchor=sym, og=og,
                                copies=cvecs, level=lvl,
                                elevated_species=elevated,
                                precedence=('属冠群前潜行' if hit else
                                            ('组级/种分化后' if elevated else '无扩张'))))

    elev_cells = counts['shared_all'] + counts['shared_partial'] + counts['shared_species'] \
        if 'shared_species' in counts else \
        counts['shared_all'] + counts['shared_partial'] + counts['single_species']
    n_elev = (counts['shared_all'] + counts['shared_partial'] +
              counts.get('single_species', 0))
    frac = counts['shared_all'] / n_elev if n_elev else 0.0
    verdict = ('PASS-dated-internal' if n_elev and frac >= 2/3 else
               'PARTIAL' if n_elev else 'NO_DATA')

    out = dict(date='2026-10-12',
               test='族3检3 属内定年版（Prunus×4/Malus×2/Pyrus×2/Rosa×2 内部先行性）',
               rows=results, counts=counts,
               n_elevated_cells=n_elev, shared_all_frac=round(frac, 3),
               verdict=verdict,
               conclusion=('锚点家族升高在属内多为全种共享——属冠群（~16 Mya）'
                           '之前的属内潜行确认' if verdict.startswith('PASS') else
                           '见 rows 与 counts'),
               honest_note='Prunus crown ~16 Mya 文献级；OG 计数 L4 代理；'
                           '组级（sect.）定年未细分')
    path = os.path.join(_HERE, 'sigma_family3_latency_test3_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'属':<10} {'锚点':<6} {'属内拷贝':<28} {'层级':<16} 先行")
    for r in results:
        print(f"{r['genus']:<10} {r['anchor']:<6} {str(r['copies']):<28} "
              f"{r['level']:<16} {r['precedence']}")
    print('格计数:', counts)
    print('判定:', verdict, f'| 全共享占比 {frac:.2f}')
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())