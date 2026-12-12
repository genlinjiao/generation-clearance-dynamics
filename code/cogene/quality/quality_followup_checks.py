#!/usr/bin/env python3
"""quality_followup_checks.py — 评审 r12 八条 major 的数据核查（全部基于已有分数，无新分数）。

R1 行置换 null 的分位数口径（带符号 vs |ρ|）；R2 混合 ARF 内检验的功效/最小可检出 δ；
R3 无关伙伴逐个留一 + 非 ARF 类结构内的 ARF 级相关；R5 描述子残差的替代调整（ARF 长度/pLDDT/双侧补丁数）；
R6 残差 δ 的块聚类 bootstrap CI；R7 excess 对池大小残差化后的类别差异。
输出: computational_botany/output/cogene_auxarf/quality_followup_checks.json
"""
import json
import os
from collections import defaultdict

import numpy as np
from scipy import stats as sps

CB = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'computational_botany')
MS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'molecular_scene')
AUX = os.path.join(CB, 'output', 'cogene_auxarf')
OUT = os.path.join(AUX, 'quality_followup_checks.json')
YY_ONLY = ['ARF4', 'ARF5', 'ARF6', 'ARF7', 'ARF8', 'ARF19']
NN_ONLY = ['ARF1', 'ARF3', 'ARF11', 'ARF12', 'ARF13', 'ARF17']
N_PERM = 10000
OUT_J = os.path.join(AUX, 'quality_followup_checks.json')


def cliffs(y, x):
    return 2.0 * sps.mannwhitneyu(y, x, alternative='two-sided').statistic / (len(y) * len(x)) - 1.0


def delta_from(s, lab):
    return cliffs(s[lab == 1], s[lab == 0])


def block_perm(keys, lab, s, seed, n=N_PERM):
    rng = np.random.default_rng(seed)
    uniq = sorted(set(keys))
    seqs = [lab[keys == u] for u in uniq]
    cuts = np.cumsum([len(x) for x in seqs])[:-1]
    obs = delta_from(s, lab)
    null = np.empty(n)
    for i in range(n):
        order = rng.permutation(len(uniq))
        parts = np.split(np.concatenate([seqs[j] for j in order]), cuts)
        lp = np.empty_like(lab)
        for j, u in enumerate(uniq):
            lp[keys == u] = parts[j]
        null[i] = delta_from(s, lp)
    return obs, null, (1.0 + np.sum(np.abs(null) >= abs(obs))) / (n + 1.0)


def cluster_ci(keys, lab, s, seed, n=N_PERM):
    rng = np.random.default_rng(seed)
    uniq = sorted(set(keys))
    idx = {u: np.where(keys == u)[0] for u in uniq}
    out = np.empty(n)
    for i in range(n):
        pick = rng.choice(len(uniq), len(uniq), replace=True)
        sel = np.concatenate([idx[uniq[j]] for j in pick])
        out[i] = delta_from(s[sel], lab[sel])
    return [round(float(np.percentile(out, 2.5)), 4), round(float(np.percentile(out, 97.5)), 4)]


res = {}

# ── R1 行置换 null 分位数（SFLC 60 对） ──
ps = [r for r in json.load(open(os.path.join(MS, 'output', 'masif_auxarf_pair_scores.json')))['rows'] if r.get('nonhub')]
iptm = json.load(open('/Users/jiaogenlin/Projects/ai-half/docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json'))
win = {(r['arf'], r['iaa']): r for r in json.load(open(os.path.join(AUX, 'cogene_window_sensitivity.json')))['rows']}
lab60 = np.array([r['sflc'] for r in ps])
arfs = sorted({r['arf'] for r in ps}); iaas = sorted({r['iaa'] for r in ps})
Lm = np.full((len(iaas), len(arfs)), np.nan)
fi, fj = [], []
for r in ps:
    fi.append(iaas.index(r['iaa'])); fj.append(arfs.index(r['arf']))
fi, fj = np.array(fi), np.array(fj)
for r in ps:
    Lm[iaas.index(r['iaa']), arfs.index(r['arf'])] = r['sflc']
r1 = {}
for name, x in (('sequence C40', np.array([win[(r['arf'], r['iaa'])]['apc_C40_top20'] for r in ps])),
                ('descriptor Gp_mean', np.array([r['Gp_mean'] for r in ps])),
                ('co-folding ipTM', np.array([float(iptm['%s__%s' % (r['arf'], r['iaa'])]) for r in ps]))):
    rng = np.random.default_rng(20261211)
    null = np.array([sps.spearmanr(x, Lm[rng.permutation(len(iaas))][fi, fj])[0] for _ in range(N_PERM)])
    obs = sps.spearmanr(x, lab60)[0]
    r1[name] = dict(obs=round(float(obs), 4), p_two_sided_abs=round(float((1 + np.sum(np.abs(null) >= abs(obs))) / (N_PERM + 1)), 4),
                    p_one_sided_upper=round(float((1 + np.sum(null >= obs)) / (N_PERM + 1)), 4),
                    null_median=round(float(np.median(null)), 4), signed_q2_5=round(float(np.percentile(null, 2.5)), 4),
                    signed_q97_5=round(float(np.percentile(null, 97.5)), 4),
                    abs_q95=round(float(np.percentile(np.abs(null), 95)), 4), abs_q97_5=round(float(np.percentile(np.abs(null), 97.5)), 4))
    print('R1 %-18s obs=%+.3f 双侧|ρ| p=%.3f 单侧上尾 p=%.3f | null 中位 %+.3f 带符号 97.5%% %+.3f | |ρ| 95%% %.3f 97.5%% %.3f' % (
        name, obs, r1[name]['p_two_sided_abs'], r1[name]['p_one_sided_upper'], r1[name]['null_median'],
        r1[name]['signed_q97_5'], r1[name]['abs_q95'], r1[name]['abs_q97_5']), flush=True)
res['R1_row_permutation_quantiles'] = r1

# ── R2 混合 ARF 内检验功效 ──
def delta_min(n1, n2, power=0.8, alpha=0.05):
    sd = np.sqrt((n1 + n2 + 1) / (3.0 * n1 * n2))
    from statistics import NormalDist
    nd = NormalDist()
    return (nd.inv_cdf(1 - alpha) + nd.inv_cdf(power)) * sd
def power_at(n1, n2, d, alpha=0.05):
    from statistics import NormalDist
    nd = NormalDist()
    sd = np.sqrt((n1 + n2 + 1) / (3.0 * n1 * n2))
    return 1 - nd.cdf(nd.inv_cdf(1 - alpha) - d / sd)
r2 = dict(within_mixed=dict(n1=15, n2=145, delta_min_80=round(delta_min(15, 145), 3), delta_min_90=round(delta_min(15, 145, 0.9), 3),
                             power_at_0_25=round(power_at(15, 145, 0.25), 3), power_at_0_31=round(power_at(15, 145, 0.31), 3), power_at_0_39=round(power_at(15, 145, 0.39), 3)),
          all_pairs=dict(n1=133, n2=298, delta_min_80=round(delta_min(133, 298), 3), power_at_0_06=round(power_at(133, 298, 0.06), 3)))
print('R2 混合 ARF 内(15 vs 145) 80%% 功效最小可检出 δ=%.3f; δ=0.25 功效 %.2f; δ=0.31 功效 %.2f | 全部 431 对最小可检出 δ=%.3f' % (
    r2['within_mixed']['delta_min_80'], r2['within_mixed']['power_at_0_25'], r2['within_mixed']['power_at_0_31'], r2['all_pairs']['delta_min_80']))
res['R2_power'] = r2

# ── R3 无关伙伴：逐个留一 + 伙伴特征 + 非 all-YES ARF 内的相关 ──
q2r = [r for r in json.load(open(os.path.join(AUX, 'quality_q2_rows.json'))) if 'obs' in r]
aud = json.load(open(os.path.join(AUX, 'y2h_label_structure_audit.json')))
med = aud['A_ARF_level']['medians']
partners = sorted({r['right'] for r in q2r})
loo = {}
for p in partners:
    v = {r['left']: r['obs'] for r in q2r if r['right'] == p}
    y = [v[a] for a in YY_ONLY]; n = [v[a] for a in NN_ONLY]
    loo[p] = dict(med_yy_only=round(float(np.median(y)), 4), med_nn_only=round(float(np.median(n)), 4),
                  p=float(sps.mannwhitneyu(y, n, alternative='two-sided').pvalue),
                  med_n_species=int(np.median([r['n'] for r in q2r if r['right'] == p])),
                  med_window_cols=int(np.median([r['C2'] for r in q2r if r['right'] == p])))
    print('R3 仅用伙伴 %-5s: 全YES %.4f vs 全NO %.4f p=%.3f | 中位物种数 %d 窗口列 %d' % (p, loo[p]['med_yy_only'], loo[p]['med_nn_only'], loo[p]['p'], loo[p]['med_n_species'], loo[p]['med_window_cols']))
irr = {a: float(np.median([r['obs'] for r in q2r if r['left'] == a])) for a in med}
nonall = sorted(set(med) - set(YY_ONLY))
rho_non = sps.spearmanr([irr[a] for a in nonall], [med[a] for a in nonall])
print('R3 非 all-YES 的 13 个 ARF 内: 无关伙伴中位 vs IAA 伙伴中位 rho=%.3f p=%.3f' % rho_non)
res['R3_partner_checks'] = dict(leave_one_partner_out=loo, ARF_level_correlation_within_13_nonallYES=dict(rho=round(float(rho_non[0]), 3), p=float(rho_non[1]), n=13))

# ── R5/R6 描述子残差：替代调整与 CI ──
q3 = json.load(open(os.path.join(MS, 'output', 'y2h_descriptor_output.json')))
rows = q3['rows']
npat = json.load(open(os.path.join(MS, 'output', 'y2h_descriptor_partner_control.json')))['patch_count']
uni = json.load(open(os.path.join(AUX, 'uniprot_domain_annotations.json')))
def mean_plddt(g):
    p = os.path.join(AUX, 'af_models', f'AF-{g}.pdb')
    b = []
    for line in open(p):
        if line.startswith('ATOM') and line[12:16].strip() == 'CA':
            b.append(float(line[60:66]))
    return float(np.mean(b))
pl = {g: mean_plddt(g) for g in sorted({r['arf'] for r in rows} | {r['iaa'] for r in rows})}
x = np.array([r['Gp_mean'] for r in rows]); lab = np.array([r['y'] for r in rows])
arf = np.array([r['arf'] for r in rows]); iaa = np.array([r['iaa'] for r in rows])
rx = sps.rankdata(x) / len(x)
rk = lambda v: sps.rankdata(v) / len(v)
feats = {
    'ARF_patch_count': rk(np.array([npat[r['arf']] for r in rows], float)),
    'ARF_and_IAA_patch_count': np.column_stack([rk(np.array([npat[r['arf']] for r in rows], float)), rk(np.array([npat[r['iaa']] for r in rows], float))]),
    'ARF_length': rk(np.array([uni[r['arf']]['length'] for r in rows], float)),
    'ARF_mean_pLDDT': rk(np.array([pl[r['arf']] for r in rows], float)),
    'all_four': np.column_stack([rk(np.array([npat[r['arf']] for r in rows], float)), rk(np.array([npat[r['iaa']] for r in rows], float)),
                                 rk(np.array([uni[r['arf']]['length'] for r in rows], float)), rk(np.array([pl[r['arf']] for r in rows], float))]),
}
r56 = {}
for name, F in feats.items():
    X = np.column_stack([np.ones(len(x)), F]) if F.ndim == 2 else np.column_stack([np.ones(len(x)), F])
    beta, *_ = np.linalg.lstsq(X, rx, rcond=None)
    resid = rx - X @ beta
    by = defaultdict(list)
    for i, l, s in zip(iaa, lab, resid):
        by[i].append((l, s))
    w = t = 0
    for i in by:
        yy = [s for l, s in by[i] if l == 1]; nn = [s for l, s in by[i] if l == 0]
        if yy and nn:
            t += 1; w += int(np.median(yy) < np.median(nn))
    r56[name] = dict(resid_delta=round(float(cliffs(resid[lab == 1], resid[lab == 0])), 4),
                     IAA_block_perm_p=round(float(block_perm(iaa, lab, resid, 20261222)[2]), 5),
                     ARF_block_perm_p=round(float(block_perm(arf, lab, resid, 20261223)[2]), 5),
                     within_IAA_sign=dict(wins=w, n=t), IAA_cluster_ci=cluster_ci(iaa, lab, resid, 20261224),
                     ARF_cluster_ci=cluster_ci(arf, lab, resid, 20261225))
    print('R5/R6 调整 %-26s 残差 δ=%+.3f | IAA 块 p=%.4f ARF 块 p=%.4f | IAA 内 %d/%d | CI IAA %s ARF %s' % (
        name, r56[name]['resid_delta'], r56[name]['IAA_block_perm_p'], r56[name]['ARF_block_perm_p'], w, t, r56[name]['IAA_cluster_ci'], r56[name]['ARF_cluster_ci']), flush=True)
r6_raw = dict(IAA_cluster_ci=cluster_ci(iaa, lab, x, 20261226), ARF_cluster_ci=cluster_ci(arf, lab, x, 20261227))
res['R5_R6_descriptor_residual'] = dict(adjustments=r56, mean_pLDDT_by_ARF={a: round(v, 1) for a, v in pl.items() if a in med})

# ── R7 excess 对池大小残差化 ──
q4r = [r for r in json.load(open(os.path.join(AUX, 'quality_q4_rows.json'))) if 'obs' in r]
arf4 = np.array([r['left'] for r in q4r]); lab4 = np.array([1 if r['group'] == 'YY' else 0 for r in q4r])
iaa4 = np.array([r['right'] for r in q4r])
exc4 = np.array([r['excess'] for r in q4r]); pool4 = np.array([r['pool'] for r in q4r], float)
am = sorted(set(arf4))
mp = np.array([np.median(pool4[arf4 == a]) for a in am]); me = np.array([np.median(exc4[arf4 == a]) for a in am])
X = np.column_stack([np.ones(len(am)), rk(mp), rk(mp) ** 2]); beta, *_ = np.linalg.lstsq(X, me, rcond=None)
resid_arf = me - X @ beta
cls = np.array([0 if a in YY_ONLY else (1 if a in NN_ONLY else 2) for a in am])
u7 = sps.mannwhitneyu(resid_arf[cls == 0], resid_arf[cls == 1], alternative='two-sided')
# 置换检验：ARF 级标签置换（19 个 ARF 的类标签置换，保持各类数）
rng = np.random.default_rng(20261228); null7 = np.empty(N_PERM)
for i in range(N_PERM):
    c = rng.permutation(cls); null7[i] = np.median(resid_arf[c == 0]) - np.median(resid_arf[c == 1])
obs7 = np.median(resid_arf[cls == 0]) - np.median(resid_arf[cls == 1])
p7 = (1 + np.sum(np.abs(null7) >= abs(obs7))) / (N_PERM + 1)
Xp = np.column_stack([np.ones(len(exc4)), rk(pool4)]); bp, *_ = np.linalg.lstsq(Xp, exc4, rcond=None); resp = exc4 - Xp @ bp
_, _, p_iaa7 = block_perm(iaa4, lab4, resp, 20261229); _, _, p_arf7 = block_perm(arf4, lab4, resp, 20261230)
res['R7_excess_pool_adjusted'] = dict(ARF_level_residual_difference=round(float(obs7), 4), ARF_label_permutation_p=round(float(p7), 4), mwu_p=float(u7.pvalue),
                                      pair_level_resid_delta=round(float(delta_from(resp, lab4)), 4), IAA_block_perm_p=round(float(p_iaa7), 5), ARF_block_perm_p=round(float(p_arf7), 5))
print('R7 excess 对池大小(二次)残差化后 ARF 级类别差=%.4f 标签置换 p=%.4f | 对级线性残差 δ=%.3f IAA 块 p=%.4f ARF 块 p=%.4f' % (obs7, p7, delta_from(resp, lab4), p_iaa7, p_arf7))

json.dump(res, open(OUT_J, 'w'), ensure_ascii=False, indent=1)
print('OK', os.path.basename(OUT_J))
