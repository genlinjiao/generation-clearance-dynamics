#!/usr/bin/env python3
"""sup_analysis_r7b.py — 共享物种数混杂的残差化/分层检验（r7 #3/#4 关键）+ 来源全量重算（#5）。

A. 深度混杂：
   A1 偏 Spearman(分数, YY/NN 标签 | 共享物种数 n)
   A2 n 三分层（<55/55-75/>75）各层内 δ
   A3 分数对 n 秩残差化后的 δ + IAA 块置换 p
B. 来源：全 551 对按 vernoux-only / this_study-only 标签各算 δ（含 discordant，两源标签不同）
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
nv = np.array([r['n'] for r in rows], dtype=float)
lab = np.array([1 if r['group'] == 'YY' else 0 for r in rows])
iaa = np.array([r['iaa'] for r in rows])

# ── A1. 偏关联（点二列 vs n 偏） ──
rx, rn = sps.rankdata(sc), sps.rankdata(nv)
ex = rx - np.polyval(np.polyfit(rn, rx, 1), rn)
d_raw = cliffs(sc[lab == 1], sc[lab == 0])
d_res = cliffs(ex[lab == 1], ex[lab == 0])
res['depth_conf_raw'] = round(float(d_raw), 4)
res['depth_conf_resid'] = round(float(d_res), 4)
print(f'A. δ raw={d_raw:.4f} | n-残差化后={d_res:.4f}', flush=True)

# ── A2. n 三分层 ──
qs = np.percentile(nv, [33, 67])
strata = {}
for name, m in (('shallow', nv <= qs[0]), ('mid', (nv > qs[0]) & (nv <= qs[1])),
                ('deep', nv > qs[1])):
    y, x = sc[m & (lab == 1)], sc[m & (lab == 0)]
    if len(y) > 8 and len(x) > 8:
        strata[name] = dict(n_yy=len(y), n_nn=len(x), delta=round(float(cliffs(y, x)), 4),
                            p=float(sps.mannwhitneyu(y, x, alternative='greater').pvalue))
res['depth_strata'] = dict(cuts=[float(qs[0]), float(qs[1])], strata=strata)
print('A2. strata:', json.dumps(res['depth_strata']), flush=True)

# ── A3. 残差化 δ 的块置换 p ──
uniq = sorted(set(iaa))
seqs = [lab[iaa == b] for b in uniq]
cuts = np.cumsum([len(s) for s in seqs])[:-1]
null = np.empty(N)
for i in range(N):
    order = rng.permutation(len(uniq))
    concat = np.concatenate([seqs[j] for j in order])
    lp = np.empty_like(lab)
    parts = np.split(concat, cuts)
    for j, b in enumerate(uniq):
        lp[iaa == b] = parts[j]
    null[i] = cliffs(ex[lp == 1], ex[lp == 0])
res['depth_resid_block_perm_p'] = round(float((null >= d_res).mean()), 5)
print(f'A3. resid δ block-perm p={res["depth_resid_block_perm_p"]}', flush=True)

# ── B. 来源全量重算（含 discordant）──
pairs = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'piya_table6_pairs.json'),
                       encoding='utf-8'))
src = {(p['arf'], p['iaa']): (p['vernoux'], p['this_study']) for p in pairs}
allrows = [r for r in full['rows'] if 'apc_C40' in r]
prov = {}
for label_name, idx in (('vernoux_only', 0), ('this_study_only', 1)):
    y_list, n_list = [], []
    for r in allrows:
        key = (r['arf'], r['iaa'])
        v = src.get(key, (None, None))[idx]
        if v == 'YES':
            y_list.append(r['apc_C40'])
        elif v == 'NO':
            n_list.append(r['apc_C40'])
    y, x = np.array(y_list), np.array(n_list)
    d = cliffs(y, x)
    u = sps.mannwhitneyu(y, x, alternative='greater')
    prov[label_name] = dict(n_yes=len(y), n_no=len(x), delta=round(float(d), 4),
                            p_one_sided=float(u.pvalue))
    print(f'B. {label_name}:', prov[label_name], flush=True)
res['provenance_full'] = prov

out = json.load(open(OUT))
out['r7_supplement']['depth_conf'] = dict(
    delta_raw=res['depth_conf_raw'], delta_resid=res['depth_conf_resid'],
    strata=res['depth_strata'], resid_block_perm_p=res['depth_resid_block_perm_p'])
out['r7_supplement']['provenance_full'] = res['provenance_full']
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)
