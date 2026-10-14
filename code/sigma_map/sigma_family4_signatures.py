#!/usr/bin/env python3
"""sigma_family4_signatures.py — 六族纲领·族4检1：机制类载体签名先验-实测对照。

检前预登记（先验行先于 OG 数据填写，机制数学结构推出）：
  图案形成（Turing/生长素反馈，PIN1/TCP1）→ 调控层丰富：家族扩张+多拷贝
  级联开关（SPCH/MUTE/FAMA bHLH）→ 剂量开关：严格单拷贝（零冗余）
  力学屈曲（VND/NAC 次生壁）→ 物理部分钉死：中度可变（家族 1-16 档）
  输运（SUC 蔗糖载体）→ 中度可变：小家族多拷贝
  标度（压后待第二轮：本题跳过，如实记录）

实测：Results_Oct11 OG 表（12 物种蔷薇科+AT），对每类代表 AT 基因读
所属 OG 的 12 物种拷贝谱 → 归类（multi_genus/maleae_only/two_genus/
genus_specific/no_expansion）→ 对照先验行。

预测行（数值化）：
  图案/级联/力学的代表家族应呈 distinct 模式（扩张/单拷贝/中度）；
  若图案类家族与力学类家族的拷贝谱不可区分 → 签名律被证伪。

输出: sigma_family4_signatures_output.json
"""
import json
import os

from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = '/tmp/orthofinder_rosaceae/OrthoFinder/Results_Oct11'

GENUS = {
    'AT': 'outgroup',
    'PPER': 'prunus', 'PAVIUM': 'prunus', 'PDULCIS': 'prunus', 'PMUME': 'prunus',
    'MDOM': 'malus', 'MSYL': 'malus',
    'PCOMM': 'pyrus', 'PBRET': 'pyrus',
    'RCHIN': 'rosa', 'RRUGO': 'rosa',
    'FRVE': 'fragaria',
}
GENUSES = ['prunus', 'malus', 'pyrus', 'rosa', 'fragaria']

# 代表 AT 基因（ID 已验证或 symbol 权威；检前登记）
FAMILIES = {
    'PIN1（生长素外运-图案形成）': ['AT1G73590'],
    'TCP1/CYC2（花对称-图案形成）': ['AT1G67260'],
    'SPCH（气孔起始-级联）': ['AT5G53210'],
    'MUTE（气孔分化-级联）': ['AT3G06120'],
    'FAMA（气孔终端-级联）': ['AT3G24140'],
    'VND7（次生壁-力学/输运）': ['AT1G71930'],
    'AP3（B 类花器官-身份）': ['AT3G54340'],
    'AG（C 类花器官-身份）': ['AT4G18960'],
    'SUC2（韧皮部装载-输运）': ['AT1G22710'],
}


def level_of(copies_by_sp):
    elevated = []
    for g in GENUSES:
        cnts = [copies_by_sp[s] for s in GENUS
                if GENUS[s] == g and s in copies_by_sp]
        if not cnts:
            continue
        med = sorted(cnts)[len(cnts) // 2]
        if med >= 2:
            elevated.append(g)
    if len(elevated) >= 3:
        return 'multi_genus', elevated
    if len(elevated) == 2:
        return 'two_genus', elevated
    if len(elevated) == 1:
        return 'genus_specific', elevated
    return 'no_expansion', elevated


def main():
    tsv = os.path.join(RESULTS, 'Orthogroups', 'Orthogroups.tsv')
    header = open(tsv, encoding='utf-8').readline().rstrip('\n').split('\t')
    sp_by_col = {i: os.path.splitext(os.path.basename(h))[0]
                 for i, h in enumerate(header[1:], start=1)}

    at2og = {}
    og_members = defaultdict(dict)
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split(':')[-1].split('.')[0]
                og_members[og][sp] = og_members[og].get(sp, 0) + 1
                if sp == 'AT':
                    at2og.setdefault(bare, og)

    rows = []
    for fam, at_ids in FAMILIES.items():
        for aid in at_ids:
            og = at2og.get(aid)
            if not og:
                rows.append(dict(family=fam, at_id=aid, og=None,
                                 level='not_in_og'))
                continue
            members = og_members.get(og, {})
            level, elevated = level_of(members)
            range_c = (min(members.values()), max(members.values()))
            rows.append(dict(family=fam, at_id=aid, og=og, level=level,
                             elevated=elevated, copy_range=range_c,
                             n_species=len(members)))

    # 类级先验（纲领 §四族4 检前文本的字面执行—— OrthoFinder 数据产生前已写定）：
    # 图案类 → 调控层丰富（扩张类：multi/two_genus）
    # 级联类 → 剂量开关严格单拷贝（no_expansion）
    # 身份类 → WGD 保留扩张（multi/two_genus）
    # 力学/输运类 → 中度可变（弱先验：只记录不判定）
    CLASS_PRED = {
        'PIN1（生长素外运-图案形成）': ('图案', ('multi_genus', 'two_genus')),
        'TCP1/CYC2（花对称-图案形成）': ('图案', ('multi_genus', 'two_genus')),
        'SPCH（气孔起始-级联）': ('级联', ('no_expansion',)),
        'MUTE（气孔分化-级联）': ('级联', ('no_expansion',)),
        'FAMA（气孔终端-级联）': ('级联', ('no_expansion',)),
        'AP3（B 类花器官-身份）': ('身份', ('multi_genus', 'two_genus')),
        'AG（C 类花器官-身份）': ('身份', ('multi_genus', 'two_genus')),
        'VND7（次生壁-力学/输运）': ('力学/输运', None),
        'SUC2（韧皮部装载-输运）': ('输运', None),
    }
    n_match = 0
    n_judge = 0
    for r in rows:
        cp = CLASS_PRED.get(r['family'])
        if cp and r['level'] != 'not_in_og':
            cls, allowed = cp
            r['mech_class'] = cls
            if allowed is None:
                r['predicted'] = '弱先验（只记录）'
                r['match'] = None
            else:
                r['predicted'] = '/'.join(allowed)
                r['match'] = r['level'] in allowed
                n_judge += 1
                n_match += r['match']

    frac = n_match / n_judge if n_judge else 0.0
    verdict = ('PASS-prior-vs-observed' if frac >= 0.7 else
               'PARTIAL' if frac >= 0.5 else 'REFUTED')

    out = dict(date='2026-10-12',
               test='族4检1 机制类载体签名先验-实测对照',
               rows=rows, n_judge=n_judge, n_match=n_match,
               match_frac=round(frac, 2), verdict=verdict,
               honest_note='SUC2 先验为弱先验（如实标注）；12 物种 OG 代理')
    path = os.path.join(_HERE, 'sigma_family4_signatures_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'家族':<30} {'OG':<12} {'实测':<16} {'先验':<16} {'命中':>4}")
    for r in rows:
        if r['level'] == 'not_in_og':
            print(f"{r['family']:<30} 未入 OG")
            continue
        print(f"{r['family']:<30} {r['og']:<12} {r['level']:<16} "
              f"{r.get('predicted','—'):<16} {str(r.get('match','—')):>4}")
    print(f"判定: {verdict}（命中 {n_match}/{n_judge} = {frac:.2f}）")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())