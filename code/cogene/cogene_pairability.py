#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""共进化管线前置可行性：宪章基因对的可配对性统计（零新查询，纯缓存盘点）。

问题：共进化协变分析（MI/DCA）需要 N 个物种的直系同源序列对。对任意基因对
(g1, g2)，可配对物种数 = 两个基因在 Compara homology 缓存中的物种覆盖交集。

口径（两层，分层报告——检16 教训：Compara 宽口径含深部旁系）：
  - strict1to1: 两基因在该物种都恰好有 1:1 orthologue
  - rep_per_species: 每物种取 perc_id 最高代表（含 one2many/many2many）

判据（预登记，写死在脚本头部）：
  - MI 类协变最低功效：≥15 物种
  - DCA 类协变可行：≥100 物种
输出：66 基因两两 2145 对的三档覆盖分布 + top 对清单 + 每基因物种覆盖数。
"""
import json, glob, os, itertools, collections

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(HERE, 'output', 'cogene_pairability.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

MI_MIN, DCA_MIN = 15, 100

def sym_of(gid):
    """AT ID -> symbol（从缓存文件或 at_tcp_list 反查，找不到用 ID 本身）。"""
    return gid

# 1) 读取全部 homology 缓存：gid -> {species: [types], best_perc: {species: perc}}
gene_species = {}   # gid -> dict species -> {'strict': bool, 'best_perc': float, 'types': set}
gene_sym = {}
for f in sorted(glob.glob(os.path.join(CACHE, 'homology_AT*.json'))):
    gid = os.path.basename(f)[len('homology_'):-len('.json')]
    try:
        d = json.load(open(f))
    except Exception:
        continue
    data = d.get('data', d) if isinstance(d, dict) else d
    if not (isinstance(data, list) and data):
        continue
    sp = {}
    for grp in data:
        for h in grp.get('homologies', []):
            src, tgt = h.get('source', {}), h.get('target', {})
            htype = h.get('type', '')
            if not htype.startswith('ortholog'):
                continue  # 旁系（within_species_paralog/other_paralog）不作为物种代表——检16 教训
            # 目标物种（homology 是以 source=AT 查询返回的）
            tspecies = tgt.get('species') or tgt.get('taxon_id')
            if tspecies is None:
                continue
            pid = tgt.get('perc_id') or 0.0
            e = sp.setdefault(tspecies, {'strict': False, 'best_perc': 0.0, 'types': set()})
            if htype == 'ortholog_one2one':
                e['strict'] = True
            e['types'].add(htype)
            if pid > e['best_perc']:
                e['best_perc'] = pid
    gene_species[gid] = sp
    gene_sym[gid] = gid

gids = sorted(gene_species)
print(f'缓存基因数: {len(gids)}')

# 每基因物种覆盖
cov = {g: {'total': len(gene_species[g]),
           'strict': sum(1 for v in gene_species[g].values() if v['strict'])}
       for g in gids}

# 2) 两两配对：共同物种数（两口径）
pairs = []
for g1, g2 in itertools.combinations(gids, 2):
    s1, s2 = gene_species[g1], gene_species[g2]
    common = set(s1) & set(s2)
    n_rep = len(common)
    n_strict = sum(1 for s in common if s1[s]['strict'] and s2[s]['strict'])
    pairs.append({'g1': gene_sym[g1], 'g2': gene_sym[g2],
                  'n_rep': n_rep, 'n_strict': n_strict})

def bucket(ps, key):
    n = len(ps)
    return {'n_pairs': n,
            'ge15': sum(1 for p in ps if p[key] >= MI_MIN),
            'ge100': sum(1 for p in ps if p[key] >= DCA_MIN),
            'median': sorted(p[key] for p in ps)[n // 2] if n else 0,
            'max': max((p[key] for p in ps), default=0)}

rep_b, strict_b = bucket(pairs, 'n_rep'), bucket(pairs, 'n_strict')

top_rep = sorted(pairs, key=lambda p: -p['n_rep'])[:20]
top_strict = sorted(pairs, key=lambda p: -p['n_strict'])[:20]

out = {
    'meta': {'cache_genes': len(gids), 'pairs_total': len(pairs),
             'criteria': {'MI_min_species': MI_MIN, 'DCA_min_species': DCA_MIN},
             'note': '描述性可行性盘点（非检验）——正式管线冻结另行落盘；'
                     '检16 教训：宽口径含深部旁系，strict1to1 与 rep_per_species 分层报告'},
    'per_gene_coverage': cov,
    'buckets': {'rep_per_species': rep_b, 'strict_1to1': strict_b},
    'top20_rep': top_rep, 'top20_strict': top_strict,
}
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)

print(f"\n两两对数: {len(pairs)}")
print(f"rep_per_species 口径: 中位 {rep_b['median']} 物种 | ≥15: {rep_b['ge15']}/{len(pairs)} | ≥100: {rep_b['ge100']}/{len(pairs)} | max {rep_b['max']}")
print(f"strict_1to1 口径:    中位 {strict_b['median']} 物种 | ≥15: {strict_b['ge15']}/{len(pairs)} | ≥100: {strict_b['ge100']}/{len(pairs)} | max {strict_b['max']}")
print('\nTop10 rep 对:')
for p in top_rep[:10]:
    print(f"  {p['g1']} × {p['g2']}: rep={p['n_rep']} strict={p['n_strict']}")
print(f"\n产物: {OUT}")
