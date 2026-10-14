#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family3_dating.py — 族3检5：定年轴定标（NJ 枝长 × 文献双校准点）。

一阶线性定年器：重建族3检4 超矩阵 NJ 主树（mafft 缓存复用）→
累计枝长深度表 → Prunus crown（16 Mya 文献级）主校准外推 →
Malus|Pyrus（25 Mya 文献窗中值）交叉反推 → 层级单调性判定。

输出: sigma_family3_dating_output.json
"""
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

from sigma_family3_tree import (  # noqa: E402
    SPECIES, GENUS_OF, WORK, SCOG, read_fasta, mafft_msa, nj_tree, leaves,
)

FROZEN = os.path.join(_HERE, 'sigma_family3_dating_predictions.json')

PRUNUS_CROWN_MYA = 16.0
MALPYR_MYA = 25.0
LIT_MALPYR_WIN = (20.0, 30.0)
LIT_PRUNUS_WIN = (10.0, 22.0)


def build_concat():
    # mafft 缓存写在 WORK（sigma_family3_tree.mafft_msa 的 out=dst+'.aln'），
    # 且 src FASTA 也拷贝到了 WORK——列 WORK 里的 .fa
    fas = sorted(f for f in os.listdir(WORK) if f.endswith('.fa'))
    gene2sp = {}
    import sigma_family3_tree as T
    tsv = os.path.join(T.RESULTS, 'Orthogroups', 'Orthogroups.tsv')
    header = open(tsv, encoding='utf-8').readline().rstrip(chr(10)).split(chr(9))
    sp_cols = header[1:]
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip(chr(10)).split(chr(9))
        if parts[0] == 'Orthogroup':
            continue
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_cols[i-1] if i-1 < len(sp_cols) else 'UNK'
            for g in cell.strip().split(', '):
                if g:
                    gene2sp[g] = sp

    concat = {s: [] for s in SPECIES}
    total = 0
    n_used = 0
    for fa in fas:
        dst = os.path.join(WORK, fa)
        aln = mafft_msa(dst)
        if not aln:
            continue
        m = {}
        for n, seq in aln:
            sp = gene2sp.get(n)
            if sp:
                m[sp] = seq
        if not set(SPECIES).issubset(m):
            continue
        L = max(len(v) for v in m.values())
        for s in SPECIES:
            concat[s].append(m[s].ljust(L, '-'))
        total += L
        n_used += 1
    return [(s, ''.join(concat[s])) for s in SPECIES], n_used, total


def depths(node, d=0.0, acc=None):
    if acc is None:
        acc = {}
    if node[0] == 'leaf':
        acc[node[1]] = d
        return acc
    _, l, r, dl, dr = node
    depths(l, d + dl, acc)
    depths(r, d + dr, acc)
    return acc


def mrca_depth(node, a, b):
    """返回 MRCA(a,b) 节点的深度；不在本子树返回 None。"""
    if node[0] == 'leaf':
        return (node[1] in (a, b)) or None
    _, l, r, dl, dr = node
    ha = contains(l, a)
    hb = contains(l, b)
    if ha and hb:
        return mrca_depth(l, a, b)
    ha2 = contains(r, a)
    hb2 = contains(r, b)
    if ha2 and hb2:
        return mrca_depth(r, a, b)
    if (ha and hb2) or (ha2 and hb):
        d = depths(node, 0.0)  # 计算当前子树根深度需从全树根起算——另行处理
        return None  # 占位，由调用方用深度表计算
    return None


def contains(node, name):
    if node[0] == 'leaf':
        return node[1] == name
    return contains(node[1], name) or contains(node[2], name)


def node_depth_map(root):
    """全树所有节点深度：从根沿枝长累计。"""
    acc = {}

    def walk(node, d):
        if node[0] == 'leaf':
            acc[('leaf', node[1])] = d
            return
        _, l, r, dl, dr = node
        acc[id(node)] = d
        walk(l, d + dl)
        walk(r, d + dr)

    walk(root, 0.0)
    return acc


def find_node(root, a, b):
    """返回包含 a、b 的最小子树节点。"""
    if root[0] == 'leaf':
        return None
    ok_l = contains(root[1], a) and contains(root[1], b)
    ok_r = contains(root[2], a) and contains(root[2], b)
    if ok_l:
        return find_node(root[1], a, b) or root[1]
    if ok_r:
        return find_node(root[2], a, b) or root[2]
    if (contains(root[1], a) or contains(root[1], b)) and \
       (contains(root[2], a) or contains(root[2], b)):
        return root
    return None


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    print('[1/3] 重建超矩阵 NJ 主树（mafft 缓存复用）…')
    rows, n_og, total_cols = build_concat()
    tree = nj_tree(rows)
    dmap = node_depth_map(tree)
    print(f'      {n_og} OG × {total_cols} 列')

    def depth_of_pair(a, b):
        node = find_node(tree, a, b)
        if node is None:
            return None
        if node[0] == 'leaf':
            return None
        return dmap.get(id(node))

    # 度量修正（实现层，判定语义不变）：NJ 为无根树，"根起深度"依赖任意
    # 二分根；正确定年度量 = 叶对 MRCA pairwise 距离（cophenetic）/2
    # （分子钟下分歧后两支各走 t，d(a,b)=2rt）。
    prunus = ['PAVIUM', 'PDULCIS', 'PMUME', 'PPER']
    smap = dict(rows)

    def mrca_dist(a, b):
        node = find_node(tree, a, b)
        if node is None or node[0] == 'leaf':
            return None
        # 沿树路径求叶对距离
        def dist_to(node, target):
            if node[0] == 'leaf':
                return 0.0 if node[1] == target else None
            _, l, r, dl, dr = node
            da = dist_to(l, target)
            if da is not None:
                return da + dl
            db = dist_to(r, target)
            if db is not None:
                return db + dr
            return None
        da = dist_to(node, a)
        db = dist_to(node, b)
        if da is None or db is None:
            return None
        return da + db

    nodes = {
        'prunus_crown': mrca_dist('PAVIUM', 'PPER'),
        'malus_crown': mrca_dist('MDOM', 'MSYL'),
        'pyrus_crown': mrca_dist('PBRET', 'PCOMM'),
        'rosa_crown': mrca_dist('RCHIN', 'RRUGO'),
        'maleae_crown': mrca_dist('MDOM', 'PBRET'),
        'prunus_maleae': mrca_dist('PAVIUM', 'MDOM'),
        'rosoideae_crown': mrca_dist('FRVE', 'RCHIN'),
        'rosoid_amygd': mrca_dist('FRVE', 'PAVIUM'),
    }
    prunus_pairs = {
        '+'.join(sorted((a, b))): mrca_dist(a, b)
        for i, a in enumerate(prunus) for b in prunus[i+1:]
    }
    print('[2/3] MRCA 距离表（分歧深度=距离/2）：')
    for k, v in nodes.items():
        print(f'      {k:18s} d={v:.5f} t=v/2={v/2:.5f}')
    print('      Prunus 两两：', {k: round(v, 4) for k, v in
                                   prunus_pairs.items()})

    # 层级单调：种对 < 属冠群 < 亚科内属间 < 亚科间
    seq = [('种对（malus/pyrus/rosa crown）',
            max(nodes['malus_crown'], nodes['pyrus_crown'],
                nodes['rosa_crown'])),
           ('属冠群（prunus crown）', nodes['prunus_crown']),
           ('亚科内属间（maleae crown）', nodes['maleae_crown']),
           ('亚科间（prunus|maleae）', nodes['prunus_maleae']),
           ('亚科间（rosoid|amygd）', nodes['rosoid_amygd'])]
    vals = [v for _, v in seq]
    monotonic = all(vals[i] <= vals[i+1] * 1.001 for i in range(len(vals)-1))

    # 定年（分歧时间=MRCA距离/2，校准比例同语义）
    d_prunus = nodes['prunus_crown'] / 2
    d_malpyr = nodes['maleae_crown'] / 2
    k1 = PRUNUS_CROWN_MYA / d_prunus
    k2 = MALPYR_MYA / d_malpyr

    dated = {}
    for k, v in nodes.items():
        if v is None:
            continue
        t = v / 2
        dated[k] = dict(mrca_dist=round(v, 5),
                        mya_via_prunus=round(t * k1, 1),
                        mya_via_malpyr=round(t * k2, 1))

    est_malpyr_fwd = d_malpyr * k1
    est_prunus_bwd = d_prunus * k2
    hit_fwd = LIT_MALPYR_WIN[0] <= est_malpyr_fwd <= LIT_MALPYR_WIN[1]
    hit_bwd = LIT_PRUNUS_WIN[0] <= est_prunus_bwd <= LIT_PRUNUS_WIN[1]

    sister_pair = min(prunus_pairs.items(), key=lambda x: x[1])
    hit_pair = sister_pair[0] in ('PDULCIS+PPER',)

    judged = {
        'cross_forward': dict(
            prediction=f'Malus|Pyrus 外推∈{LIT_MALPYR_WIN}',
            observed=f'{est_malpyr_fwd:.1f} Mya', hit=bool(hit_fwd)),
        'cross_backward': dict(
            prediction=f'Prunus crown 反推∈{LIT_PRUNUS_WIN}',
            observed=f'{est_prunus_bwd:.1f} Mya', hit=bool(hit_bwd)),
        'hierarchy_monotonic': dict(
            prediction='种对<属冠群<亚科内属间<亚科间 MRCA 距离单调',
            observed='; '.join(f'{n}={v:.4f}' for n, v in seq),
            hit=bool(monotonic)),
        'pairwise_completion': dict(
            prediction='PDULCIS+PPER 为 Prunus 内最浅对',
            observed=f'{sister_pair[0]}={sister_pair[1]:.4f}',
            hit=bool(hit_pair)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-dated-calibrated' if n_hit >= 3
               else f'PARTIAL {n_hit}/4')

    out = dict(date='2026-10-12',
               test='族3检5 定年轴定标（NJ 枝长 × 文献双校准点交叉验证）',
               n_og=n_og, total_cols=total_cols,
               scale_k1_mya_per_t=round(k1, 4),
               scale_k2_mya_per_t=round(k2, 4),
               metric='MRCA pairwise distance / 2 (cophenetic, root-free)',
               nodes=dated, prunus_pairs=prunus_pairs,
               est_malpyr_fwd_mya=round(est_malpyr_fwd, 1),
               est_prunus_bwd_mya=round(est_prunus_bwd, 1),
               judged=judged, n_hit=n_hit, verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_family3_dating_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'[3/3] 判定: {verdict}（命中 {n_hit}/4）')
    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} observed={v['observed'][:80]}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
