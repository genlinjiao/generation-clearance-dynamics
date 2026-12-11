#!/usr/bin/env python3
"""sup_analysis_r7.py — notes r7 补充分析（#3/#4 #5）。

1. 共享物种数混杂：C40 分数 vs n（每对共享物种数 35-111）+ n 在 YY/NN 组的分布（#3/#4）
2. 来源分层：Vernoux-only 与 this_study-only 标签分别重算 δ（#5 批次零假设）
"""
import json, os
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
N = 10000
rng = np.random.default_rng(20261211)
res = {}


def cliffs(y, x):
    uy = np.concatenate([y, x])
    ranks = sps.rankdata(uy)
    U = ranks[:len(y)].sum() - len(y) * (len(y) + 1) / 2
    return 2 * U / (len(y) * len(x)) - 1


full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('n')
        and r.get('group') in ('YY', 'NN')]
sc = np.array([r['apc_C40'] for r in rows])
nn_n = np.array([r['n'] for r in rows])
grp = np.array([r['group'] for r in rows])

# ── 1. 共享物种数混杂 ──
r_n, p_n = sps.spearmanr(nn_n, sc)
u_n = sps.mannwhitneyu(nn_n[grp == 'YY'], nn_n[grp == 'NN'])
res['shared_species_confound'] = dict(
    n_pairs=len(rows), range=[int(nn_n.min()), int(nn_n.max())],
    spearman_n_score=round(float(r_n), 4), p=round(float(p_n), 4),
    n_median_yy=float(np.median(nn_n[grp == 'YY'])),
    n_median_nn=float(np.median(nn_n[grp == 'NN'])),
    mwu_groups_p=round(float(u_n.pvalue), 4),
    note='共享物种数 vs C40 分数 + 共享数在 YY/NN 组的分布（聚合可比性混杂）')
print('1. shared species:', res['shared_species_confound'], flush=True)

# ── 2. 来源分层 δ（#5）──
pairs = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'piya_table6_pairs.json'),
                       encoding='utf-8'))
src = {(p['arf'], p['iaa']): (p['vernoux'], p['this_study']) for p in pairs}
strata = {}
for label_name, idx in (('vernoux_only', 0), ('this_study_only', 1)):
    y_list, n_list = [], []
    for r in rows:
        key = (r['arf'], r['iaa'])
        if key not in src:
            continue
        v = src[key][idx]
        if v == 'YES':
            y_list.append(r['apc_C40'])
        elif v == 'NO':
            n_list.append(r['apc_C40'])
    y, x = np.array(y_list), np.array(n_list)
    d = cliffs(y, x)
    u = sps.mannwhitneyu(y, x, alternative='greater')
    strata[label_name] = dict(n_yes=len(y), n_no=len(x), delta=round(float(d), 4),
                              p_one_sided=float(u.pvalue))
    print(f'2. {label_name}:', strata[label_name], flush=True)
res['provenance_strata'] = dict(
    strata=strata,
    note='单源标签分层重算（Vernoux-only / Piya-new-only）——批次零假设直接检验')
json.dump(res, open('/tmp/r7_supplement.json', 'w'), ensure_ascii=False, indent=1)

out = json.load(open(OUT))
out['r7_supplement'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)
