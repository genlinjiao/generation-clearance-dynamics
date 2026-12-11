#!/usr/bin/env python3
"""sup_analysis_r6.py — notes r6 补充分析（#4 #5）。

1. 窗口敏感性三 δ 的 IAA 块置换 p（#4——敏感性分析与全稿结构 null 标准一致）
2. MSA 偏相关的 IAA 行置换 p（#5——偏相关推断同样继承行内依赖）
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
res = {}


def cliffs(y, x):
    uy = np.concatenate([y, x])
    ranks = sps.rankdata(uy)
    U = ranks[:len(y)].sum() - len(y) * (len(y) + 1) / 2
    return 2 * U / (len(y) * len(x)) - 1


def partial_spearman(x, y, z):
    rx, ry, rz = sps.rankdata(x), sps.rankdata(y), sps.rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return sps.pearsonr(ex, ey)[0]


# ── 1. 窗口三 δ 的 IAA 块置换 ──
ws = json.load(open('/tmp/win_sens_v1_backup.json'))
rows = [r for r in ws['rows'] if r['group'] in ('YY', 'NN')]
iaa = np.array([r['iaa'] for r in rows])
grp = np.array([r['group'] for r in rows])
uniq = sorted(set(iaa))
seqs_g = [grp[iaa == b] for b in uniq]
cuts = np.cumsum([len(s) for s in seqs_g])[:-1]
res['window_block_perm'] = {}
for w in ('C30', 'C40', 'C50'):
    sc = np.array([r[f'apc_{w}'] for r in rows])
    d_obs = cliffs(sc[grp == 'YY'], sc[grp == 'NN'])
    null = np.empty(N)
    for i in range(N):
        order = rng.permutation(len(uniq))
        concat = np.concatenate([seqs_g[j] for j in order])
        gp = np.empty_like(grp)
        parts = np.split(concat, cuts)
        for j, b in enumerate(uniq):
            gp[iaa == b] = parts[j]
        null[i] = cliffs(sc[gp == 'YY'], sc[gp == 'NN'])
    res['window_block_perm'][w] = dict(
        delta=round(float(d_obs), 4),
        p_iaa_block_perm=round(float((null >= d_obs).mean()), 5))
    print(w, res['window_block_perm'][w], flush=True)

# ── 2. MSA 偏相关的 IAA 行置换（96 对全矩阵）──
iptm_raw = json.load(open(os.path.join(
    HALF, 'docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json')))
depth = {}
for f in glob.glob(os.path.join(MSA, '*.a3m')):
    g = os.path.basename(f).replace('.a3m', '')
    depth[g] = sum(1 for line in open(f) if line.startswith('>'))
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(CB, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()

iaas = sorted(set(k[1] for k in sflc))
arfs = sorted(set(k[0] for k in sflc))
L = np.full((len(iaas), len(arfs)), np.nan)
for (a, i), v in sflc.items():
    L[iaas.index(i), arfs.index(a)] = v
iv, dv, fi, fj = [], [], [], []
for k, v in iptm_raw.items():
    a, i = k.split('__')
    if (a, i) in sflc and a in depth and i in depth:
        iv.append(float(v))
        dv.append(min(depth[a], depth[i]))
        fi.append(iaas.index(i))
        fj.append(arfs.index(a))
iv, dv = np.array(iv), np.array(dv)
fi, fj = np.array(fi), np.array(fj)
lab = L[fi, fj]
pr_obs = partial_spearman(iv, lab, dv)
null_p = np.empty(N)
for i in range(N):
    Lp = L[rng.permutation(len(iaas))]
    null_p[i] = partial_spearman(iv, Lp[fi, fj], dv)
p_perm = float((np.abs(null_p) >= abs(pr_obs)).mean())
res['msa_partial_row_perm'] = dict(
    n=len(iv), partial_rho=round(float(pr_obs), 4),
    p_iaa_row_perm=round(p_perm, 5),
    note='ipTM–SFLC 秩偏相关（控制 MSA 深度）在 IAA 行置换 null 下的 p')
print('MSA partial row perm:', res['msa_partial_row_perm'], flush=True)

out = json.load(open(OUT))
out['r6_supplement'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)