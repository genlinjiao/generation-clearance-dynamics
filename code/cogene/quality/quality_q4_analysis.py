#!/usr/bin/env python3
"""quality_q4_analysis.py — Q4 物种配对行置换 null 的判定（冻结 quality_round_freeze_20261212.json#Q4）。

逐对统计: obs / null_mean / excess = obs − null_mean / z；
检验: (i) ARF 级 全YES vs 全NO（null_mean 与 excess）；(ii) 431 对 obs / null_mean / excess 的 δ 与
IAA/ARF 块置换；(iii) 混合 ARF 内 15 vs 145（描述性）；复现检查 obs 对存档 apc_C40；池大小相关。
输出: output/cogene_auxarf/quality_q4_summary.json
"""
import json
import os
from collections import defaultdict

import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
ODIR = os.path.join(HERE, 'output', 'cogene_auxarf')
N_PERM = 10000
YY_ONLY = ['ARF4', 'ARF5', 'ARF6', 'ARF7', 'ARF8', 'ARF19']
NN_ONLY = ['ARF1', 'ARF3', 'ARF11', 'ARF12', 'ARF13', 'ARF17']


def cliffs(y, x):
    return 2.0 * sps.mannwhitneyu(y, x, alternative='two-sided').statistic / (len(y) * len(x)) - 1.0


def delta_from(s, lab):
    return cliffs(s[lab == 1], s[lab == 0])


def block_perm(keys, lab, s, seed):
    rng = np.random.default_rng(seed)
    uniq = sorted(set(keys))
    seqs = [lab[keys == u] for u in uniq]
    cuts = np.cumsum([len(x) for x in seqs])[:-1]
    obs = delta_from(s, lab)
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        order = rng.permutation(len(uniq))
        parts = np.split(np.concatenate([seqs[j] for j in order]), cuts)
        lp = np.empty_like(lab)
        for j, u in enumerate(uniq):
            lp[keys == u] = parts[j]
        null[i] = delta_from(s, lp)
    return obs, (1.0 + np.sum(np.abs(null) >= abs(obs))) / (N_PERM + 1.0)


def main():
    rows = [r for r in json.load(open(os.path.join(ODIR, 'quality_q4_rows.json'))) if 'obs' in r]
    lab = np.array([1 if r['group'] == 'YY' else 0 for r in rows])
    arf = np.array([r['left'] for r in rows])
    iaa = np.array([r['right'] for r in rows])
    obs = np.array([r['obs'] for r in rows])
    nmean = np.array([r['null_mean'] for r in rows])
    exc = np.array([r['excess'] for r in rows])
    z = np.array([r['z'] for r in rows])
    pool = np.array([r['pool'] for r in rows], dtype=float)
    ref = np.array([r['ref_apc_C40'] for r in rows])
    out = dict(n_pairs=len(rows), n_YY=int(lab.sum()), n_perm_per_pair=40)
    rep = sps.spearmanr(obs, ref)
    out['reproduction'] = dict(spearman_vs_archived=round(float(rep[0]), 6), max_abs_diff=round(float(np.max(np.abs(obs - ref))), 4),
                               delta_pooled=round(float(delta_from(obs, lab)), 4))
    print('复现检查: obs vs 存档 Spearman=%.6f 最大差=%.4f | δ(obs)=%.4f' % (rep[0], np.max(np.abs(obs - ref)), out['reproduction']['delta_pooled']))

    # ── (ii) 431 对：三种统计的 δ + 块置换 ──
    stats_block = {}
    for name, s in (('obs', obs), ('null_mean', nmean), ('excess', exc), ('z', z)):
        d = delta_from(s, lab)
        _, p_iaa = block_perm(iaa, lab, s, 20261218)
        _, p_arf = block_perm(arf, lab, s, 20261219)
        stats_block[name] = dict(delta=round(float(d), 4), IAA_block_p=round(float(p_iaa), 5), ARF_block_p=round(float(p_arf), 5),
                                 med_YY=round(float(np.median(s[lab == 1])), 4), med_NN=round(float(np.median(s[lab == 0])), 4))
        print('%-9s δ=%+.4f | YY 中位 %.4f NN 中位 %.4f | IAA 块置换 p=%.4f | ARF 块置换 p=%.4f' % (
            name, d, np.median(s[lab == 1]), np.median(s[lab == 0]), p_iaa, p_arf), flush=True)
    out['pair_level'] = stats_block

    # ── (i) ARF 级：全YES vs 全NO（中位） ──
    arm = {}
    for name, s in (('obs', obs), ('null_mean', nmean), ('excess', exc)):
        m = {a: float(np.median(s[arf == a])) for a in set(arf)}
        y = [m[a] for a in YY_ONLY]
        n = [m[a] for a in NN_ONLY]
        u = sps.mannwhitneyu(y, n, alternative='two-sided')
        arm[name] = dict(med_yy_only=round(float(np.median(y)), 4), med_nn_only=round(float(np.median(n)), 4), p=float(u.pvalue),
                         perfect_separation=bool(min(y) > max(n) or max(y) < min(n)))
        print('ARF 级 %-9s 全YES %.4f vs 全NO %.4f: p=%.4f 完全分离=%s' % (name, np.median(y), np.median(n), u.pvalue, arm[name]['perfect_separation']))
    out['ARF_level'] = arm

    # ── 池大小相关 ──
    pm = {a: float(np.median(pool[arf == a])) for a in set(arf)}
    c_pool = {a: float(np.median(pool[arf == a])) for a in set(arf)}
    common = sorted(set(pm) & set(arm['obs'].get('medians', {})) or set(pm))
    rho_pool_obs = sps.spearmanr([pm[a] for a in common], [float(np.median(obs[arf == a])) for a in common])
    rho_pool_null = sps.spearmanr([pm[a] for a in common], [float(np.median(nmean[arf == a])) for a in common])
    rho_pool_exc = sps.spearmanr([pm[a] for a in common], [float(np.median(exc[arf == a])) for a in common])
    out['pool_size'] = dict(n_arf=len(common), spearman_ARFmedian_pool_vs_obs=round(float(rho_pool_obs[0]), 3), p_obs=float(rho_pool_obs[1]),
                            spearman_pool_vs_null_mean=round(float(rho_pool_null[0]), 3), p_null=float(rho_pool_null[1]),
                            spearman_pool_vs_excess=round(float(rho_pool_exc[0]), 3), p_excess=float(rho_pool_exc[1]))
    print('池大小(ARF 级): vs obs rho=%.3f p=%.1e | vs null_mean rho=%.3f p=%.1e | vs excess rho=%.3f p=%.1e' % (
        rho_pool_obs[0], rho_pool_obs[1], rho_pool_null[0], rho_pool_null[1], rho_pool_exc[0], rho_pool_exc[1]))

    # ── (iii) 混合 ARF 内 ──
    mixed = sorted(set(arf) - set(YY_ONLY) - set(NN_ONLY))
    m = np.isin(arf, mixed)
    w = {}
    for name, s in (('obs', obs), ('excess', exc)):
        yy, nn = s[m & (lab == 1)], s[m & (lab == 0)]
        w[name] = dict(n_yy=len(yy), n_nn=len(nn), med_yy=round(float(np.median(yy)), 4), med_nn=round(float(np.median(nn)), 4),
                       p_two_sided=float(sps.mannwhitneyu(yy, nn, alternative='two-sided').pvalue))
        print('混合 ARF 内 %-7s YY(%d) %.4f vs NN(%d) %.4f p=%.3f' % (name, len(yy), np.median(yy), len(nn), np.median(nn), w[name]['p_two_sided']))
    out['within_mixed_ARFs'] = w

    # 逐对：excess 为正的比例、z 分布
    out['excess_distribution'] = dict(frac_positive=round(float((exc > 0).mean()), 4), median_z=round(float(np.median(z)), 3),
                                      frac_z_gt_2=round(float((z > 2).mean()), 4))
    print('excess>0 的对: %.1f%% | 中位 z=%.3f | z>2 的对: %.1f%%' % (100*(exc > 0).mean(), np.median(z), 100*(z > 2).mean()))
    json.dump(out, open(os.path.join(ODIR, 'quality_q4_summary.json'), 'w'), ensure_ascii=False, indent=1)
    print('OK quality_q4_summary.json')


if __name__ == '__main__':
    main()
