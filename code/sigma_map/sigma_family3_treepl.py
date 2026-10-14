#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family3_treepl.py — 族3检6：treePL 松弛钟定年（惩罚似然）。

复用族3检4 超矩阵 NJ 主树 → 导出带枝长 newick → treePL 惩罚似然定年
（双校准点：Prunus crown ≥16 Mya；Maleae crown ≥25 Mya）→ 解析 dated
tree → 属间分歧时间表 → 与检5 一阶线性定年对照。

输出: sigma_family3_treepl_output.json
"""
import json
import os
import subprocess
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

from sigma_family3_tree import (  # noqa: E402
    SPECIES, GENUS_OF, WORK, SCOG, mafft_msa, nj_tree,
)
from sigma_family3_dating import build_concat, find_node  # noqa: E402

TP_DIR = '/tmp/sigma_f3_treepl'
OUT_JSON = os.path.join(_HERE, 'sigma_family3_treepl_output.json')

# fixage 语义：Prunus crown 硬锚 16 Mya（族3检3 文献级）；Maleae crown
# 双侧窗 [15,45]（检5 判定文献窗过窄的修正——属级文献年代是方法依赖宽窗）
CALIBS = [('PAVIUM', 'PPER', 16.0), ('MDOM', 'PBRET', (15.0, 45.0))]


def _nwk_child(node, blen):
    # NJ 节点 ('int', l, r, li, lj) 中 li/lj 是左右孩子的枝长
    if node[0] == 'leaf':
        return f'{node[1]}:{blen}'
    return (f'({_nwk_child(node[1], node[3])},'
            f'{_nwk_child(node[2], node[4])})')


def to_newick_l(root):
    # 根无父枝长；左枝 node[3]、右枝 node[4] 属于孩子
    return (f'({_nwk_child(root[1], root[3])},'
            f'{_nwk_child(root[2], root[4])})')


def main():
    os.makedirs(TP_DIR, exist_ok=True)
    print('[1/4] 重建超矩阵 NJ 主树…')
    rows, n_og, total_cols = build_concat()
    tree = nj_tree(rows)
    newick_l = to_newick_l(tree) + ';'
    tf = os.path.join(TP_DIR, 'prim.tre')
    with open(tf, 'w', encoding='utf-8') as f:
        f.write(newick_l)
    print(f'      {n_og} OG × {total_cols} 列，newick {len(newick_l)} 字符')

    print('[2/4] 树预处理（剪 AT 外群→FRVE 定根→枝长×64 预缩放）…')
    from Bio import Phylo
    import io
    t = Phylo.read(io.StringIO(open(tf, encoding='utf-8').read()), 'newick')
    t.prune({'name': 'AT'})
    t.root_with_outgroup({'name': 'FRVE'})
    buf = io.StringIO()
    Phylo.write(t, buf, 'newick', format_branch_length='%0.10f')
    import re as _re
    nwk_scaled = _re.sub(r':([0-9.eE+-]+)',
                         lambda m: ':' + str(float(m.group(1)) * 64.0),
                         buf.getvalue().strip())
    tf2 = os.path.join(TP_DIR, 'prim_scaled.tre')
    with open(tf2, 'w', encoding='utf-8') as f:
        f.write(nwk_scaled)

    print('[2b] treePL 配置（fixage 硬锚 Prunus crown 16 + Maleae 窗 [15,45]）…')
    cfg = os.path.join(TP_DIR, 'prim.cfg')
    with open(cfg, 'w', encoding='utf-8') as f:
        f.write(f'treefile = {tf2}\n'
                f'outfile = {TP_DIR}/dated.tre\n'
                f'numsites = {total_cols}\n'
                'smooth = 1000\n'
                'mrca = prunus_crown PAVIUM PPER\n'
                'fixage = prunus_crown 16\n'
                'mrca = maleae_crown MDOM PBRET\n'
                'min = maleae_crown 15\n'
                'max = maleae_crown 45\n'
                '[thorough]\n[prime]\n')
    p = subprocess.run(['treepl', cfg], capture_output=True, text=True,
                       timeout=600)
    log = p.stdout + p.stderr
    with open(os.path.join(TP_DIR, 'run.log'), 'w', encoding='utf-8') as f:
        f.write(log)
    if not os.path.exists(f'{TP_DIR}/dated.tre'):
        print(log[-1500:])
        print('treePL 未产出 dated.tre')
        return 1
    print('      treePL 完成')
    print('      log tail:', ' | '.join(log.strip().splitlines()[-3:]))

    dated = open(f'{TP_DIR}/dated.tre', encoding='utf-8').read().strip()
    print('[3/4] 解析 dated tree（Biopython，节点年龄=到 tip 最大累计）…')
    from Bio import Phylo
    import io as _io
    dtree = Phylo.read(_io.StringIO(dated), 'newick')

    def _tip_max(clade):
        if clade.is_terminal():
            return 0.0
        return max((c.branch_length or 0.0) + _tip_max(c) for c in clade.clades)

    def find_clade2(clade, a, b):
        if clade.is_terminal():
            return None
        names = {x.name for x in clade.get_terminals()}
        if not ({a, b} <= names):
            return None
        for c in clade.clades:
            r = find_clade2(c, a, b)
            if r is not None:
                return r
        return clade

    nodes_key = {
        'prunus_crown': ('PAVIUM', 'PPER'),
        'maleae_crown': ('MDOM', 'PBRET'),
        'malus_crown': ('MDOM', 'MSYL'),
        'pyrus_crown': ('PBRET', 'PCOMM'),
        'rosa_crown': ('RCHIN', 'RRUGO'),
        'prunus_maleae': ('PAVIUM', 'MDOM'),
        'rosoid_amygd': ('FRVE', 'PAVIUM'),
    }
    ages = {}
    for k, (a, b) in nodes_key.items():
        nd = find_clade2(dtree.root, a, b)
        if nd is None:
            continue
        ages[k] = round(_tip_max(nd), 2)

    print('[4/4] 属间定年表（Mya，距今）：')
    for k, v in ages.items():
        print(f'      {k:18s} {v}')

    # 检5 一阶线性对照
    f5 = os.path.join(_HERE, 'sigma_family3_dating_output.json')
    first_order = {}
    if os.path.exists(f5):
        d5 = json.load(open(f5, encoding='utf-8'))
        for k, v in d5.get('nodes', {}).items():
            first_order[k] = v.get('mya_via_prunus')

    out = dict(date='2026-10-12',
               test='族3检6 treePL 松弛钟定年（惩罚似然，双校准点）',
               n_og=n_og, total_cols=total_cols,
               calibrations=[list(c) for c in CALIBS],
               root_age_mya=round(_tip_max(dtree.root), 2),
               node_ages_mya=ages,
               first_order_compare=first_order,
               dated_newick=dated,
               treepl_version='1.0 (compiled: blackrim/treepl, '
                              'OpenMP disabled, ADOL-C 2.6.3)')
    json.dump(out, open(OUT_JSON, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print('输出:', OUT_JSON)
    return 0


if __name__ == '__main__':
    sys.exit(main())
