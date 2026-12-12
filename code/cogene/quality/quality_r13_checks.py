#!/usr/bin/env python3
"""r13 补算：ARF 内检验的块置换版 + ARF 级其他蛋白性质协变量（类别 vs 各协变量）。"""
import json
import numpy as np
from scipy import stats as sps
import cogene_auxarf_full as full

aud = json.load(open('output/cogene_auxarf/y2h_label_structure_audit.json'))
med = aud['A_ARF_level']['medians']
fullj = json.load(open('output/cogene_auxarf/cogene_auxarf_full_output.json'))
YY = ['ARF4', 'ARF5', 'ARF6', 'ARF7', 'ARF8', 'ARF19']
NN = ['ARF1', 'ARF3', 'ARF11', 'ARF12', 'ARF13', 'ARF17']
MX = sorted(set(med) - set(YY) - set(NN))
rows431 = [r for r in fullj['rows'] if r.get('group') in ('YY', 'NN') and 'apc_C40' in r]
sub = [r for r in rows431 if r['arf'] in MX]
s = np.array([r['apc_C40'] for r in sub])
lab = np.array([1 if r['group'] == 'YY' else 0 for r in sub])
arf = np.array([r['arf'] for r in sub])
iaa = np.array([r['iaa'] for r in sub])


def cliffs(y, x):
    return 2 * sps.mannwhitneyu(y, x, alternative='two-sided').statistic / (len(y) * len(x)) - 1


def bp(keys, seed):
    rng = np.random.default_rng(seed)
    u = sorted(set(keys))
    seqs = [lab[keys == k] for k in u]
    cuts = np.cumsum([len(x) for x in seqs])[:-1]
    obs = cliffs(s[lab == 1], s[lab == 0])
    null = np.empty(10000)
    for i in range(10000):
        parts = np.split(np.concatenate([seqs[j] for j in rng.permutation(len(u))]), cuts)
        lp = np.empty_like(lab)
        for j, k in enumerate(u):
            lp[keys == k] = parts[j]
        null[i] = cliffs(s[lp == 1], s[lp == 0])
    return obs, (1 + np.sum(np.abs(null) >= abs(obs))) / 10001


d0, p_iaa = bp(iaa, 20261301)
_, p_arf = bp(arf, 20261302)
H = dict(n=len(sub), n_YY=int(lab.sum()), delta=round(float(d0), 4),
         nominal_p_one_sided=float(sps.mannwhitneyu(s[lab == 1], s[lab == 0], alternative='greater').pvalue),
         IAA_block_perm_p=round(float(p_iaa), 4), ARF_block_perm_p=round(float(p_arf), 4))

cov = {}
for a in sorted(med):
    seqs = full.read_r116(full.MAPPING[a])
    at = seqs['arabidopsis_thaliana']
    L = sum(1 for c in at if c != '-')
    lo = next(c for c, ch in enumerate(at) if ch != '-' and sum(1 for x in at[:c + 1] if x != '-') == int(L * 0.60) + 1)
    names = [n for n in sorted(seqs) if len(seqs[n]) == len(at)]
    M = np.array([[ord(ch) for ch in seqs[n][lo:]] for n in names])
    gap = (M == ord('-')).mean(0)
    keep = gap <= 0.9
    ent = []
    for j in np.where(keep)[0]:
        p = np.bincount(M[:, j]) / len(names)
        p = p[p > 0]
        ent.append(float(-(p * np.log2(p)).sum()))
    cov[a] = dict(depth=int(np.median([r['n'] for r in rows431 if r['arf'] == a and r.get('n')])),
                  n_species_rows=len(names), gap_frac=round(float(gap.mean()), 3),
                  mean_col_entropy=round(float(np.mean(ent)), 3), n_cols=int(keep.sum()), score=med[a])
G = {}
for k in ('depth', 'n_species_rows', 'gap_frac', 'mean_col_entropy', 'n_cols'):
    y = [cov[a][k] for a in YY]
    n = [cov[a][k] for a in NN]
    rho = sps.spearmanr([cov[a][k] for a in sorted(med)], [med[a] for a in sorted(med)])
    G[k] = dict(med_yy_only=float(np.median(y)), med_nn_only=float(np.median(n)),
                class_p=float(sps.mannwhitneyu(y, n, alternative='two-sided').pvalue),
                perfect_separation=bool(min(y) > max(n) or max(y) < min(n)),
                spearman_with_score=round(float(rho[0]), 3), p_score=float(rho[1]))
res = json.load(open('output/cogene_auxarf/quality_followup_checks.json'))
res['R13_within_mixed_block_aware'] = H
res['R13_ARF_level_covariates'] = dict(summary=G, by_ARF=cov)
json.dump(res, open('output/cogene_auxarf/quality_followup_checks.json', 'w'), ensure_ascii=False, indent=1)
print('H 混合 7 ARF 内 (%d 对, YY %d): δ=%.3f 名义单侧 p=%.3f | IAA 块置换 p=%.3f | ARF 块置换 p=%.3f' % (
    len(sub), lab.sum(), d0, H['nominal_p_one_sided'], p_iaa, p_arf))
for k, v in G.items():
    print('G %-17s 全YES %.3f vs 全NO %.3f | 类别 p=%.4f 完全分离=%s | 与 ARF 中位分 rho=%+.3f p=%.4f' % (
        k, v['med_yy_only'], v['med_nn_only'], v['class_p'], v['perfect_separation'], v['spearman_with_score'], v['p_score']))
