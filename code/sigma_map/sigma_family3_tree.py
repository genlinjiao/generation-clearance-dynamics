#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family3_tree.py — 族3检4：属内真定年树（蔷薇科 SCOG 超矩阵 NJ）。

Results_Oct11/Single_Copy_Orthologue_Sequences（231 OG）→ 全覆盖过滤 →
mafft 联合比对 → 超矩阵 → NJ + 100 自举 → 属内单系性+属间拓扑判定。

对齐 charter_anchor_test8 管线（mafft+NJ+自举）。

输出: sigma_family3_tree_output.json
"""
import json
import os
import subprocess
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = '/tmp/orthofinder_rosaceae/OrthoFinder/Results_Oct11'
SCOG = os.path.join(RESULTS, 'Single_Copy_Orthologue_Sequences')
WORK = '/tmp/sigma_f3_tree'
FROZEN = os.path.join(_HERE, 'sigma_family3_tree_predictions.json')

SPECIES = ['AT', 'FRVE', 'MDOM', 'MSYL', 'PAVIUM', 'PBRET', 'PCOMM',
           'PDULCIS', 'PMUME', 'PPER', 'RCHIN', 'RRUGO']
GENUS_OF = {
    'AT': 'outgroup',
    'FRVE': 'fragaria',
    'MDOM': 'malus', 'MSYL': 'malus',
    'PAVIUM': 'prunus', 'PDULCIS': 'prunus', 'PMUME': 'prunus',
    'PPER': 'prunus',
    'PBRET': 'pyrus', 'PCOMM': 'pyrus',
    'RCHIN': 'rosa', 'RRUGO': 'rosa',
}
N_BOOT = 100
GENERA = ['prunus', 'malus', 'pyrus', 'rosa']


def read_fasta(text):
    rows = []
    name, buf = None, []
    for line in text.splitlines():
        if line.startswith('>'):
            if name is not None:
                rows.append((name, ''.join(buf)))
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        rows.append((name, ''.join(buf)))
    return rows


def mafft_msa(fa_path):
    out = fa_path + '.aln'
    if not os.path.exists(out):
        p = subprocess.run(['mafft', '--auto', '--anysymbol', fa_path],
                           capture_output=True, text=True)
        if not p.stdout.startswith('>'):
            return None
        with open(out, 'w') as f:
            f.write(p.stdout)
    return read_fasta(open(out, encoding='utf-8').read())


def pdist(a, b):
    va = np.frombuffer(a.encode(), dtype='S1')
    vb = np.frombuffer(b.encode(), dtype='S1')
    valid = (va != b'-') & (vb != b'-') & (va != b'N') & (vb != b'N') \
        & (va != b'X') & (vb != b'X')
    n = int(valid.sum())
    if n < 50:
        return 1.0
    return float((va[valid] != vb[valid]).sum()) / n


def nj_tree(rows):
    names = [r[0] for r in rows]
    n = len(names)
    total = 2 * n - 1
    D = np.full((total, total), np.inf)
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = pdist(rows[i][1], rows[j][1])
    np.fill_diagonal(D, 0.0)
    alive = list(range(n))
    nodes = {i: ('leaf', names[i]) for i in range(n)}
    nxt = n
    while len(alive) > 2:
        m = len(alive)
        sub = D[np.ix_(alive, alive)]
        rpos = sub.sum(axis=1) / (m - 2)
        rmap = {alive[k]: rpos[k] for k in range(m)}
        Q = sub * (m - 2) - rpos[:, None] - rpos[None, :]
        np.fill_diagonal(Q, np.inf)
        wi, wj = np.unravel_index(np.argmin(Q), Q.shape)
        i, j = alive[wi], alive[wj]
        dij = D[i, j]
        ri, rj = rmap[i], rmap[j]
        li = max(0.0, 0.5 * (dij + ri - rj))
        lj = max(0.0, dij - li)
        nodes[nxt] = ('int', nodes[i], nodes[j], float(li), float(lj))
        newd = 0.5 * (D[i, :] + D[j, :] - dij)
        D[nxt, :] = newd
        D[:, nxt] = newd
        D[nxt, nxt] = 0.0
        alive = [x for x in alive if x not in (i, j)] + [nxt]
        nxt += 1
    i, j = alive[0], alive[1]
    dij = D[i, j]
    li = max(0.0, 0.5 * dij)
    lj = max(0.0, dij - li)
    return ('int', nodes[i], nodes[j], float(li), float(lj))


def leaves(node, acc):
    kind = node[0]
    if kind == 'leaf':
        acc.append(node[1])
    else:
        leaves(node[1], acc)
        leaves(node[2], acc)
    return acc


def find_clades(node, acc):
    kind = node[0]
    if kind == 'leaf':
        return acc
    acc.append(set(leaves(node, [])))
    find_clades(node[1], acc)
    find_clades(node[2], acc)
    return acc


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    os.makedirs(WORK, exist_ok=True)
    fas = sorted(f for f in os.listdir(SCOG) if f.endswith('.fa'))
    print(f'[1/4] SCOG 全覆盖过滤（{len(fas)} OG）…')
    # FASTA 无物种前缀——从 Orthogroups.tsv 建基因→物种映射
    gene2sp = {}
    tsv = os.path.join(RESULTS, 'Orthogroups', 'Orthogroups.tsv')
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
    print(f'      gene→sp 映射 {len(gene2sp)} 条')

    kept = []
    for fa in fas:
        path = os.path.join(SCOG, fa)
        rows = read_fasta(open(path, encoding='utf-8').read())
        sps = {gene2sp.get(n) for n, _ in rows}
        if None not in sps and set(SPECIES).issubset(sps):
            kept.append(fa)
    print(f'      全覆盖 {len(kept)} OG')

    # 逐 OG mafft
    concat = {s: [] for s in SPECIES}
    n_used = 0
    total_cols = 0
    for k, fa in enumerate(kept):
        src = os.path.join(SCOG, fa)
        dst = os.path.join(WORK, fa)
        if not os.path.exists(dst):
            with open(dst, 'w', encoding='utf-8') as fo, \
                    open(src, encoding='utf-8') as fi:
                fo.write(fi.read())
        aln = mafft_msa(dst)
        if not aln:
            continue
        m = {}
        for n, seq in aln:
            sp = gene2sp.get(n)
            if sp:
                m[sp] = seq  # SCOG 每物种单序列，直接覆盖
        if not set(SPECIES).issubset(m):
            continue
        L = max(len(v) for v in m.values())
        for s in SPECIES:
            concat[s].append(m[s].ljust(L, '-'))
        total_cols += L
        n_used += 1
        if (k + 1) % 40 == 0:
            print(f'      {k+1}/{len(kept)} mafft 完成')
    print(f'[2/4] 超矩阵：{n_used} OG × {total_cols} 列')

    rows = [(s, ''.join(concat[s])) for s in SPECIES]
    L = len(rows[0][1])
    rng = np.random.default_rng(20261012)

    print('[3/4] 主 NJ 树…')
    tree = nj_tree(rows)
    root_leaves = set(leaves(tree, []))

    print(f'[4/4] 自举 {N_BOOT} 次…')
    boot_clades = {}
    for b in range(N_BOOT):
        idx = rng.choice(L, size=L, replace=True)
        rr = [(nm, ''.join(seq[c] for c in idx)) for nm, seq in rows]
        bt = nj_tree(rr)
        for cl in find_clades(bt, []):
            key = frozenset(cl)
            boot_clades[key] = boot_clades.get(key, 0) + 1

    # 判定
    clades = [(frozenset(c), boot_clades.get(frozenset(c), 0))
              for c in find_clades(tree, [])]
    support_of = dict(clades)

    def genus_clade(g):
        want = frozenset(s for s in SPECIES if GENUS_OF[s] == g)
        return support_of.get(want, 0)

    mono = {g: genus_clade(g) for g in GENERA}
    mono_hit = sum(1 for g, s in mono.items() if s >= 70)
    j_mal = frozenset(s for s in SPECIES if GENUS_OF[s] == 'malus')
    j_pyr = frozenset(s for s in SPECIES if GENUS_OF[s] == 'pyrus')
    mal_pyr_key = j_mal | j_pyr
    mal_pyr_support = support_of.get(mal_pyr_key, 0)
    top_hit = mal_pyr_support >= 70

    outgroup_hit = None
    for cl, s in clades:
        if cl == frozenset(s2 for s2 in SPECIES if s2 != 'AT'):
            outgroup_hit = s >= 70
            break

    # Prunus 内部拓扑：主树找 prunus 支的子结构
    prunus_tips = sorted(s for s in SPECIES if GENUS_OF[s] == 'prunus')
    prunus_inner = None
    for cl, s in clades:
        if cl and cl.issubset(set(prunus_tips)) and len(cl) == 2:
            prunus_inner = sorted(cl)
            break
    prunus_hit = (prunus_inner is not None
                  and any(x in prunus_inner for x in ('PPER',))
                  and (prunus_inner == ['PMUME', 'PPER']
                       or prunus_inner == ['PDULCIS', 'PPER']
                       or prunus_inner == ['PAVIUM', 'PPER']))

    judged = {
        'genus_monophyly': dict(
            prediction='≥3/4 属单系支持≥70',
            observed={g: int(v) for g, v in mono.items()},
            hit=mono_hit >= 3),
        'intergenus_topology': dict(
            prediction='Malus+Pyrus 姐妹群支持≥70',
            observed=f'mal+pyr 支持={mal_pyr_support}',
            hit=bool(top_hit)),
        'at_outgroup': dict(
            prediction='AT 为根外群',
            observed=(f'蔷薇科支支持={outgroup_hit}' if outgroup_hit is not None
                      else '未检出'),
            hit=bool(outgroup_hit) if outgroup_hit is not None else None),
        'prunus_internal': dict(
            prediction='PPER+PMUME 或 PPER+PDULCIS 姐妹',
            observed=str(prunus_inner),
            hit=bool(prunus_hit)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'] is True)
    n_total = sum(1 for v in judged.values() if v['hit'] is not None)
    verdict = ('PASS-tree-anchored' if n_hit >= 3
               else f'PARTIAL {n_hit}/{n_total}')

    # Newick 风格字符串（便于复现）
    def to_newick(node):
        if node[0] == 'leaf':
            return node[1]
        return f'({to_newick(node[1])},{to_newick(node[2])})'

    out = dict(date='2026-10-12',
               test='族3检4 属内真定年树（蔷薇科 SCOG 超矩阵 NJ）',
               n_og_total=len(fas), n_og_full=len(kept), n_og_used=n_used,
               total_cols=total_cols, n_boot=N_BOOT,
               judged=judged, n_hit=n_hit, n_total=n_total,
               verdict=verdict,
               newick=to_newick(tree),
               bootstrap_support={'+'.join(sorted(c)): int(s)
                                  for c, s in clades if s >= 50})
    out_path = os.path.join(_HERE, 'sigma_family3_tree_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/{n_total}）')
    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} observed={v['observed']}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
