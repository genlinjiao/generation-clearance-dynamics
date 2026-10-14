#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test16.py — 族1检16：茄科串联带精查（TCP3 八拷贝自聚类甄别）。

8 条 align_seq（茄科 4 物种×2 拷贝，vs AT TCP3 比对序列）两两 pdist →
贪心二分 → 簇构成/簇间-簇内距离 → 共线 WGD 对 vs 串联甄别。

输出: sigma_strata_test16_output.json
"""
import json
import os
import sys
from itertools import combinations

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)

FROZEN = os.path.join(_HERE, 'sigma_strata_test16_predictions.json')
SOLAN = ['solanum_tuberosum', 'solanum_lycopersicum_gca000188115v5cm',
         'capsicum_annuum', 'nicotiana_attenuata']
AT_TCP3 = 'AT1G53230'


def load_aligns():
    p = os.path.join(SL, 'data', 'cache_homology',
                     f'homology_{AT_TCP3}.json')
    d = json.load(open(p, encoding='utf-8'))
    rows = {}
    for h in d['data'][0]['homologies']:
        sp = h['target'].get('species', '')
        if sp in SOLAN:
            rows.setdefault(sp, []).append(
                dict(id=h['target']['id'],
                     seq=h['target'].get('align_seq', ''),
                     src_seq=h['source'].get('align_seq', ''),
                     perc=h['target'].get('perc_id')))
    return rows


def project_to_at(seq, src_seq):
    """同一比对两行：source(AT) 非 gap 列的 target 字符=AT 参照列投影。"""
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def pdist_on_columns(a, b):
    va = np.frombuffer(a.encode(), dtype='S1')
    vb = np.frombuffer(b.encode(), dtype='S1')
    valid = (va != b'-') & (vb != b'-') & (va != b'X') & (vb != b'X') & \
        (va != b'*') & (vb != b'*')
    n = int(valid.sum())
    if n < 50:
        return 1.0
    return float((va[valid] != vb[valid]).sum()) / n


def pdist(a, b):
    return pdist_on_columns(a, b)


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    rows = load_aligns()
    items = []
    for sp in SOLAN:
        for r in sorted(rows.get(sp, []), key=lambda x: x['id']):
            items.append(dict(sp=sp, id=r['id'], seq=r['seq'],
                              src_seq=r['src_seq'], perc=r['perc']))
    print(f'[1/3] 八拷贝装载: {len(items)} 条')
    n = len(items)
    cols = [project_to_at(it['seq'], it['src_seq']) for it in items]
    L = max(len(c) for c in cols)
    cols = [c.ljust(L, '-') for c in cols]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = pdist(cols[i], cols[j])
    np.fill_diagonal(D, 0.0)

    # 贪心二分：找最大分离的两组（简单谱系贪心——最远对做种子，按近邻分配）
    iu = np.triu_indices(n, 1)
    imax = int(np.argmax(D[iu]))
    a, b = iu[0][imax], iu[1][imax]
    groupA = {a}
    groupB = set(range(n)) - {a, b} | {b}
    groupB.discard(a)
    # 重新分配：按到种子距离
    groupA, groupB = {a}, {b}
    for k in range(n):
        if k in (a, b):
            continue
        (groupA if D[k, a] <= D[k, b] else groupB).add(k)
    print(f'[2/3] 贪心二分: A={sorted(groupA)} B={sorted(groupB)}')

    def sp_of(i):
        return items[i]['sp']

    speciesA = [sp_of(i) for i in groupA]
    speciesB = [sp_of(i) for i in groupB]
    sym = all(speciesA.count(s) == 1 and speciesB.count(s) == 1
              for s in SOLAN)

    inner = [D[i, j] for i, j in combinations(groupA, 2)] + \
        [D[i, j] for i, j in combinations(groupB, 2)]
    between = [D[i, j] for i in groupA for j in groupB]
    med_in = float(np.median(inner)) if inner else None
    med_bt = float(np.median(between)) if between else None
    ratio = med_bt / med_in if med_in else 0
    print(f'[3/3] 簇内中位={med_in:.4f} 簇间中位={med_bt:.4f} 比值={ratio:.2f}')

    # 每拷贝与 AT 的 perc_id（共线两簇应各自近似恒定）
    perc_by = [{ 'cluster': 'A' if i in groupA else 'B',
                 'sp': sp_of(i), 'id': items[i]['id'],
                 'perc': items[i]['perc']} for i in range(n)]

    # 主判据（更直接）：同物种对 vs 跨物种对距离
    # 串联模型→同物种对显著更近；WGD 共线模型→无显著差异
    same_sp, cross_sp = [], []
    for i, j in combinations(range(n), 2):
        (same_sp if sp_of(i) == sp_of(j) else cross_sp).append(D[i, j])
    m_same = float(np.median(same_sp)) if same_sp else None
    m_cross = float(np.median(cross_sp)) if cross_sp else None
    tandem_wins = m_same is not None and m_cross is not None and \
        m_same < m_cross * 0.9  # 同物种对至少近 10%
    j1b = not tandem_wins  # WGD 共线=同物种对不特别近
    j2b = ratio >= 1.5
    j3b = sym
    judged = {
        'same_vs_cross': dict(
            prediction='WGD 共线：同物种对不显著近于跨物种对',
            observed=f'同物种中位={m_same:.4f} 跨物种={m_cross:.4f} '
                     f'（ tandem 预测同物种更近）',
            hit=bool(j1b)),
        'two_cluster_gap': dict(prediction='贪心二分簇间/簇内≥1.5',
                                observed=f'{med_in:.4f} vs {med_bt:.4f} '
                                         f'(ratio={ratio:.2f})',
                                hit=bool(j2b)),
        'species_symmetry': dict(prediction='物种对称 2+2',
                                 observed=f'A={speciesA} B={speciesB}',
                                 hit=bool(j3b)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-solanaceae-wgd' if n_hit >= 2
               else ' tandem 解释成立' if n_hit <= 1 else f'PARTIAL {n_hit}/3')

    out = dict(date='2026-10-12',
               test='族1检16 茄科串联带精查（TCP3 八拷贝自聚类甄别）',
               items=perc_by, dist_matrix=D.round(4).tolist(),
               clusterA=[items[i]['id'] for i in groupA],
               clusterB=[items[i]['id'] for i in groupB],
               med_inner=round(med_in, 4), med_between=round(med_bt, 4),
               ratio=round(ratio, 2),
               judged=judged, n_hit=n_hit, verdict=verdict.strip())
    out_path = os.path.join(_HERE, 'sigma_strata_test16_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
