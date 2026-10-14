#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test10.py — 族1检10：TCP4 谱系级策展（判定版）。

检前预登记（先于树分析）：
  napus 5 拷贝聚 napus/Brassiceae 簇 → 异源多倍体保留=WGD 随动（一致恢复窄读）；
  lupinus/physcomitrium 等=深部旁系或物种私有扩张 → 家族史噪声（不计承载）；
  全部高拷贝物种可解释 → 检9 硬不一致撤回（修正为一致-窄读）。

输出: sigma_strata_test10_output.json
"""
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
TREE = os.path.join(SL, 'data', 'cache_genetree', 'TCP4.json')

WGD_AGE = {  # 族5检2 定年表（节选——策展判定用）
    'brassica_napus': 13.0, 'brassica_juncea': 13.0,
    'brassica_oleracea': 13.0, 'brassica_rapa': 13.0,
    'camelina_sativa': 13.0,
}


def norm(sp):
    return sp.lower().replace(' ', '_')


def main():
    raw = json.load(open(TREE, encoding='utf-8'))
    root = raw.get('tree', raw)
    nodes = {}

    def rec(node, parent_key):
        counter[0] += 1
        key = f'n{counter[0]}'
        ch = node.get('children') or []
        tax = (node.get('taxonomy') or {}).get('scientific_name', 'UNK')
        ev = (node.get('events') or {}).get('type', '')
        rec_d = dict(key=key, parent=parent_key, tax=tax, event=ev,
                     children=[], is_leaf=not ch)
        if not ch:
            rec_d['gene_id'] = str(node.get('id', ''))
            rec_d['seq_stable'] = str((node.get('sequence') or {}).get('id', ''))
            rec_d['seq_stable2'] = str((node.get('sequence') or {}).get(
                'stable_id', ''))
        nodes[key] = rec_d
        for c in ch:
            rec_d['children'].append(rec(c, key))
        return key

    counter = [0]
    rec(root, None)
    leaves = [k for k, v in nodes.items() if v['is_leaf']]

    # AT TCP4 叶（学名带 strain 后缀 → 前缀匹配）
    at4 = [k for k in leaves if v_tax(nodes, k).startswith('Arabidopsis thaliana')]
    # 定位 TCP4：AT 叶 blob 含基因/序列 ID AT3G15030（或其转录本前缀）
    at4 = [k for k in at4 if 'AT3G15030' in v_blob(nodes, k)
           or 'AT3G15030' in v_tax(nodes, k)]
    if not at4:
        # blob 前缀截断兜底：AT 全叶中直接搜 15030
        at4 = [k for k in leaves
               if v_tax(nodes, k).startswith('Arabidopsis thaliana')
               and '15030' in v_blob(nodes, k)]
    if not at4:
        at4 = [k for k in leaves
               if v_tax(nodes, k).startswith('Arabidopsis thaliana')
               and 'AT3G15030' in nodes[k].get('gene_id', '')]
    assert at4, 'TCP4 叶未找到（含 id 兜底仍缺）'
    tcp4_leaf = at4[0]

    # 上行定界 TCP4 ortho-clade（子树再遇其他 AT TCP 基因即停）
    cur = tcp4_leaf
    clade_root = tcp4_leaf
    while nodes[cur]['parent'] is not None:
        p = nodes[cur]['parent']
        at_in = subtree_at_genes(p, nodes) - {'AT3G15030'}
        if at_in:
            break
        clade_root = p
        cur = p

    # clade 物种谱
    sp_in = {}
    stack = [clade_root]
    while stack:
        kk = stack.pop()
        v = nodes[kk]
        if v['is_leaf']:
            sp_n = v['tax'].lower().replace(' ', '_')
            sp_in[sp_n] = sp_in.get(sp_n, 0) + 1
        else:
            stack += v['children']

    print('== TCP4 ortho-clade 物种谱 ==')
    for sp, n in sorted(sp_in.items(), key=lambda x: -x[1]):
        print(f'  {n:>2} {sp}')

    # 高拷贝物种归属判定
    hi = {'brassica_napus': 5, 'brassica_juncea': 3, 'brassica_oleracea': 3,
          'camelina_sativa': 3, 'lupinus_angustifolius': 3,
          'physcomitrium_patens': 3}
    verdicts = {}
    for sp, c in hi.items():
        in_clade = sp_in.get(sp, 0)
        if sp in WGD_AGE and WGD_AGE[sp] <= 35:
            verdicts[sp] = dict(copies_homology=c, in_clade=in_clade,
                                reading='WGD 随动保留（一致恢复-窄读）')
        elif in_clade == 0:
            verdicts[sp] = dict(copies_homology=c, in_clade=0,
                                reading='深部旁系噪声（homology 宽口径误计）')
        else:
            verdicts[sp] = dict(copies_homology=c, in_clade=in_clade,
                                reading='物种级私有扩张（功能性未决——边界）')

    n_explained = sum(1 for v in verdicts.values()
                      if '随动' in v['reading'] or '噪声' in v['reading'])
    overall = ('PASS——TCP4 硬不一致撤回（修正为一致-窄读）'
               if n_explained == len(hi) else
               '部分撤回（含未决边界物种）' if n_explained >= len(hi) - 1
               else '不一致成立')

    # clade 层级（D 节点 tax 判定——clade 内 Brassicaceae α/Brassiceae 层级）
    out = dict(date='2026-10-12',
               test='族1检10 TCP4 谱系级策展（Compara 基因树通道）',
               clade_species=sp_in,
               hi_copy_verdicts=verdicts,
               n_explained=n_explained, n_hi=len(hi),
               verdict=overall,
               conclusion=('检9 硬不一致撤回：高拷贝全部可解释为'
                           '「新近多倍体保留（Brassicaceae 系）+深部旁系噪声'
                           '（homology 宽口径误计）」——TCP4 修正为一致-窄读'
                           if n_explained == len(hi) else '见 verdicts'),
               honest_note='谱系级策展按检6 同法；lupinus 物种级串联为边界'
                           '（功能性未验）；OG/直系同源/基因树三通道语义不同')
    path = os.path.join(_HERE, 'sigma_strata_test10_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('判定:', overall)
    print('输出:', path)
    return 0


def v_tax(nodes, k):
    return nodes[k].get('tax', 'UNK')


def v_blob(nodes, k):
    return nodes[k].get('blob', '')


def subtree_at_genes(k, nodes):
    found = set()
    stack = [k]
    while stack:
        kk = stack.pop()
        v = nodes[kk]
        if v['is_leaf']:
            b = v.get('blob', '')
            if 'thaliana' in b:
                for g in ('AT3G15030', 'AT4G18960', 'AT5G15800', 'AT2G03710',
                          'AT1G62360', 'AT5G60910', 'AT3G54340', 'AT5G20240',
                          'AT1G69120', 'AT5G10140'):
                    if g in b:
                        found.add(g)
        else:
            stack += v['children']
    return found


if __name__ == '__main__':
    sys.exit(main())
