#!/usr/bin/env python3
"""sup_analysis_r5.py — notes r5 补充分析（#5 #6/#10 + #8 点估计敏感性精确表述）。

1. Y2H δ 的 cluster bootstrap CI（IAA 块与 ARF 块重采样）——结构尊重的效应量区间
2. ipTM–SFLC 偏相关（控制 MSA 深度）——#5 混杂是否吸收关联
3. discordant 处理方式的效应量敏感性精确表（#8：剔除 inflation 如实量化）
"""
import json, os, glob
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
MSA = os.path.join(MS, 'pdb_cache', 'pb1', 'matrix96_msa')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
N = 10000
rng = np.random.default_rng(20261211)

full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
score = np.array([r['apc_C40'] for r in rows])
lab = np.array([1 if r['group'] == 'YY' else 0 for r in rows])
iaa = np.array([r['iaa'] for r in rows])
arf = np.array([r['arf'] for r in rows])
res = {}


def cliffs(y, x):
    uy = np.concatenate([y, x])
    ranks = sps.rankdata(uy)
    U = ranks[:len(y)].sum() - len(y) * (len(y) + 1) / 2
    return 2 * U / (len(y) * len(x)) - 1


def delta_of(lab_, sc):
    return cliffs(sc[lab_ == 1], sc[lab_ == 0])


# ── 1. cluster bootstrap CI（IAA 块 / ARF 块）──
d_obs = delta_of(lab, score)
for name, blocks in (('iaa', iaa), ('arf', arf)):
    uniq = sorted(set(blocks))
    bd = np.empty(N)
    for b in range(N):
        sel = rng.integers(0, len(uniq), len(uniq))
        idx = np.concatenate([np.where(blocks == uniq[r])[0] for r in sel])
        if len(set(lab[idx])) < 2:
            bd[b] = np.nan
            continue
        bd[b] = delta_of(lab[idx], score[idx])
    bd = bd[~np.isnan(bd)]
    res[f'y2h_delta_cluster_ci_{name}'] = dict(
        ci=[round(float(np.percentile(bd, 2.5)), 4),
            round(float(np.percentile(bd, 97.5)), 4)],
        n_blocks=len(uniq), method='块有放回重采样 10000 次')
    print(f'1. {name} cluster CI:', res[f'y2h_delta_cluster_ci_{name}'], flush=True)

# ── 2. MSA 深度偏相关（ipTM–SFLC 控制 depth）──
ps = json.load(open(os.path.join(MS, 'output', 'masif_auxarf_pair_scores.json')))
iptm_raw = json.load(open(os.path.join(
    HALF, 'docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json')))
depth = {}
for f in glob.glob(os.path.join(MSA, '*.a3m')):
    g = os.path.basename(f).replace('.a3m', '')
    depth[g] = sum(1 for line in open(f) if line.startswith('>'))
iv, sv, dv = [], [], []
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(CB, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()
for k, v in iptm_raw.items():
    a, i = k.split('__')
    if (a, i) in sflc and a in depth and i in depth:
        iv.append(float(v)); sv.append(sflc[(a, i)]); dv.append(min(depth[a], depth[i]))
iv, sv, dv = map(np.array, (iv, sv, dv))
r_raw = sps.spearmanr(iv, sv)
# 偏相关：秩残差化
def partial_spearman(x, y, z):
    rx, ry, rz = sps.rankdata(x), sps.rankdata(y), sps.rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return sps.pearsonr(ex, ey)
pr, pp = partial_spearman(iv, sv, dv)
res['iptm_partial_msa_depth'] = dict(
    n=len(iv), rho_raw=round(float(r_raw[0]), 4), p_raw=round(float(r_raw[1]), 4),
    rho_partial=round(float(pr), 4), p_partial=round(float(pp), 4),
    note='ipTM–SFLC 秩偏相关控制较浅链 MSA 深度（96 对全矩阵）')
print('2. partial:', res['iptm_partial_msa_depth'], flush=True)

# ── 3. discordant 效应量敏感性精确表（#8）──
grp = np.array([r['group'] for r in full['rows'] if 'apc_C40' in r])
sc_all = np.array([r['apc_C40'] for r in full['rows'] if 'apc_C40' in r])
d_excl = cliffs(sc_all[grp == 'YY'], sc_all[grp == 'NN'])
d_nn = cliffs(sc_all[grp == 'YY'], np.concatenate([sc_all[grp == 'NN'], sc_all[grp == 'mix']]))
d_yy = cliffs(np.concatenate([sc_all[grp == 'YY'], sc_all[grp == 'mix']]), sc_all[grp == 'NN'])
res['discordant_delta_sensitivity'] = dict(
    delta_excluding=round(float(d_excl), 4),
    delta_mix_into_nn=round(float(d_nn), 4),
    delta_mix_into_yy=round(float(d_yy), 4),
    inflation_from_exclusion=round(float(d_excl - max(d_nn, d_yy)), 4),
    note='剔除 discordant 使点估计升高——效应量对剔除规则敏感(方向不变)，如实量化')
print('3. delta sensitivity:', res['discordant_delta_sensitivity'], flush=True)

out = json.load(open(OUT))
out['r5_supplement'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)
