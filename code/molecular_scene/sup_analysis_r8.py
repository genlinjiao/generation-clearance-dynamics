#!/usr/bin/env python3
"""sup_analysis_r8.py — 深度分层异质性分解（notes r8 #2/#4/#9）。

1. mid 层蛋白组成（ARF/IAA 计数）
2. 去 mid 层后的 δ（shallow+deep 合并）
3. leave-one-protein-out：全矩阵 δ 的 IAA-out / ARF-out 分布
4. mid 层内 leave-one-protein-out
5. mid 层 YY/NN 组的 n 分布复核
"""
import json, os
import numpy as np
from scipy import stats as sps
from collections import Counter

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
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
nv = np.array([r['n'] for r in rows], dtype=float)
lab = np.array([1 if r['group'] == 'YY' else 0 for r in rows])
arf = np.array([r['arf'] for r in rows])
iaa = np.array([r['iaa'] for r in rows])
mid = (nv > 60) & (nv <= 78)

# 1. mid 层组成
res['mid_composition'] = dict(
    arfs=dict(Counter(arf[mid])), iaas=dict(Counter(iaa[mid])),
    n_pairs=int(mid.sum()),
    yy_frac_mid=round(float(lab[mid].mean()), 3),
    yy_frac_all=round(float(lab.mean()), 3))
print('1. mid 组成:', json.dumps(res['mid_composition'], ensure_ascii=False)[:400], flush=True)

# 2. 去 mid 层
y, x = sc[~mid & (lab == 1)], sc[~mid & (lab == 0)]
d_nomid = cliffs(y, x)
res['delta_without_mid'] = dict(
    delta=round(float(d_nomid), 4),
    p=float(sps.mannwhitneyu(y, x, alternative='greater').pvalue),
    n_yy=len(y), n_nn=len(x))
print('2. 去 mid:', res['delta_without_mid'], flush=True)

# 3. leave-one-protein-out（全矩阵）
for tag, arr in (('iaa', iaa), ('arf', arf)):
    ds = []
    for p in sorted(set(arr)):
        m = arr != p
        yy_, nn_ = sc[m & (lab == 1)], sc[m & (lab == 0)]
        if len(yy_) > 10 and len(nn_) > 10:
            ds.append((p, round(float(cliffs(yy_, nn_)), 4)))
    vals = [d for _, d in ds]
    res[f'lop_{tag}'] = dict(min=min(vals), max=max(vals),
                             min_protein=min(ds, key=lambda t: t[1]),
                             note='leave-one-protein-out δ 全矩阵')
    print(f'3. LOP {tag}: min={min(vals)} ({min(ds, key=lambda t: t[1])[0]}) max={max(vals)}',
          flush=True)

# 4. mid 层内 LOP
ds_mid = []
for p in sorted(set(iaa[mid])):
    m = mid & (iaa != p)
    yy_, nn_ = sc[m & (lab == 1)], sc[m & (lab == 0)]
    if len(yy_) > 8 and len(nn_) > 8:
        ds_mid.append((p, round(float(cliffs(yy_, nn_)), 4)))
res['lop_mid_iaa'] = ds_mid
print('4. mid 内 LOP(IAA):', ds_mid, flush=True)

out = json.load(open(OUT))
out['r8_supplement'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)
