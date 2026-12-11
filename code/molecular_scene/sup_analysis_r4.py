#!/usr/bin/env python3
"""sup_analysis_r4.py — notes r4 评审补充分析（#4 #5 #6 #7）。

1. KW（discordant 位置）块置换 p（#6）
2. 合并敏感性 δ 的块置换 p + ordinal 趋势检验（NN<mix<YY）+块置换 p（#7）
3. cluster bootstrap（IAA 行重采样）Δ=|ρ_desc|-|ρ_iptm| CI（#4）
4. 双侧 p：Y2H MWU 双侧、ipTM/desc/c40 Spearman 双侧（#5）
"""
import json, os
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
N = 10000
SEED = 20261211
rng = np.random.default_rng(SEED)

full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN', 'mix')]
score = np.array([r['apc_C40'] for r in rows])
grp = np.array([r['group'] for r in rows])
iaa = np.array([r['iaa'] for r in rows])
ordv = np.where(grp == 'NN', 0, np.where(grp == 'mix', 1, 2))
res = {}


# ── 1. KW 块置换（#6）──
kw_obs = sps.kruskal(score[grp == 'YY'], score[grp == 'NN'], score[grp == 'mix']).statistic
uniq = sorted(set(iaa))
seqs = [grp[iaa == b] for b in uniq]
cuts = np.cumsum([len(s) for s in seqs])[:-1]
null = np.empty(N)
for i in range(N):
    order = rng.permutation(len(uniq))
    concat = np.concatenate([seqs[j] for j in order])
    gp_new = np.empty_like(grp)
    parts = np.split(concat, cuts)
    for j, b in enumerate(uniq):
        gp_new[iaa == b] = parts[j]
    null[i] = sps.kruskal(score[gp_new == 'YY'], score[gp_new == 'NN'],
                          score[gp_new == 'mix']).statistic
res['kw_block_perm'] = dict(stat=round(float(kw_obs), 3),
                            p_iaa_block_perm=round(float((null >= kw_obs).mean()), 5))
print('1. KW block perm:', res['kw_block_perm'], flush=True)

# ── 2. 合并敏感性块置换 + ordinal 趋势（#7）──
yy = score[grp == 'YY']
nn = score[grp == 'NN']
mix = score[grp == 'mix']
# 块置换：合并方案的标签向量（mix 归 NN 或归 YY）
sens = {}
for name, mix_to in (('mix_into_nn', 'NN'), ('mix_into_yy', 'YY')):
    lab2 = np.where(grp == 'mix', mix_to, grp)
    d_obs = (lambda y, x: 2 * sps.mannwhitneyu(y, x, alternative='greater').statistic
             / (len(y) * len(x)) - 1)(score[lab2 == 'YY'], score[lab2 == 'NN'])
    seqs2 = [lab2[iaa == b] for b in uniq]
    null2 = np.empty(N)
    for i in range(N):
        order = rng.permutation(len(uniq))
        concat = np.concatenate([seqs2[j] for j in order])
        lp = np.empty_like(lab2)
        parts = np.split(concat, cuts)
        for j, b in enumerate(uniq):
            lp[iaa == b] = parts[j]
        null2[i] = (lambda y, x: 2 * sps.mannwhitneyu(y, x, alternative='greater').statistic
                    / (len(y) * len(x)) - 1)(score[lp == 'YY'], score[lp == 'NN'])
    sens[name] = dict(delta=round(float(d_obs), 4),
                      p_iaa_block_perm=round(float((null2 >= d_obs).mean()), 5))
# ordinal 趋势
rho_o, p_o = sps.spearmanr(ordv, score)
seqs3 = [ordv[iaa == b] for b in uniq]
null3 = np.empty(N)
for i in range(N):
    order = rng.permutation(len(uniq))
    concat = np.concatenate([seqs3[j] for j in order])
    op = np.empty_like(ordv)
    parts = np.split(concat, cuts)
    for j, b in enumerate(uniq):
        op[iaa == b] = parts[j]
    null3[i] = sps.spearmanr(op, score)[0]
res['discordant_block_perm'] = dict(
    sensitivity=sens,
    ordinal_trend=dict(spearman=round(float(rho_o), 4), p_nominal=round(float(p_o), 6),
                       p_iaa_block_perm=round(float((null3 >= rho_o).mean()), 5),
                       note='NN=0 < mix=1 < YY=2 序数趋势'))
print('2. discordant block perm:', json.dumps(res['discordant_block_perm']), flush=True)

# ── 3. cluster bootstrap Δ（#4）──
ps = json.load(open(os.path.join(MS, 'output', 'masif_auxarf_pair_scores.json')))
rows60 = [r for r in ps['rows'] if r['nonhub']]
iptm_raw = json.load(open(os.path.join(
    HALF, 'docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json')))
pairs = [dict(arf=r['arf'], iaa=r['iaa'], sflc=r['sflc'], desc=r['Gp_mean'],
              iptm=float(iptm_raw[f"{r['arf']}__{r['iaa']}"]))
         for r in rows60 if f"{r['arf']}__{r['iaa']}" in iptm_raw]
lab = np.array([p['sflc'] for p in pairs])
iaas = sorted(set(p['iaa'] for p in pairs))
desc = np.array([p['desc'] for p in pairs])
ipt = np.array([p['iptm'] for p in pairs])
iaa_idx = np.array([iaas.index(p['iaa']) for p in pairs])
# 行重采样（12 行有放回）
bd = np.empty(N)
for b in range(N):
    rows_sel = rng.integers(0, len(iaas), len(iaas))
    idx = np.concatenate([np.where(iaa_idx == r)[0] for r in rows_sel])
    if np.std(desc[idx]) == 0 or np.std(ipt[idx]) == 0 or np.std(lab[idx]) == 0:
        bd[b] = np.nan
        continue
    bd[b] = abs(sps.spearmanr(desc[idx], lab[idx])[0]) - abs(sps.spearmanr(ipt[idx], lab[idx])[0])
bd = bd[~np.isnan(bd)]
res['delta_cluster_bootstrap'] = dict(
    ci=[round(float(np.percentile(bd, 2.5)), 4), round(float(np.percentile(bd, 97.5)), 4)],
    p_le0=round(float((bd <= 0).mean()), 4),
    note='IAA 行 cluster bootstrap（12 行有放回）——比 pair 级更保守的 Δ 推断')
print('3. cluster boot Δ:', res['delta_cluster_bootstrap'], flush=True)

# ── 4. 双侧 p（#5）──
yy2 = score[grp == 'YY']; nn2 = score[grp == 'NN']
res['two_sided'] = dict(
    y2h_mwu_two_sided=float(sps.mannwhitneyu(yy2, nn2, alternative='two-sided').pvalue),
    sflc_desc_two_sided=float(sps.spearmanr(desc, lab)[1]),
    sflc_iptm_two_sided=float(sps.spearmanr(ipt, lab)[1]))
print('4. two-sided:', res['two_sided'], flush=True)

out = json.load(open(OUT))
out['r4_supplement'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)
