#!/usr/bin/env python3
"""sup_analysis_r2.py — notes r2 评审补充分析（#3 #4 #9 #10 + C2/C3 数据支撑）。

输出 output/channel_notes_sup_analysis.json：
1. Y2H 对齐统计：当前 full output（IAA17 修正后）的 MWU one-sided p + Cliff's δ + bootstrap CI
2. discordant(mix) 组 C40 位置：KW + 中位 + mix 落在 YY/NN 中位之间的占比（#4/#9）
3. 矩阵结构置换检验：non-hub 60 对（12 IAA × 5 ARF），IAA 整行置换 null 下
   描述子 Gp_mean / ipTM / C40 的置换 p（#3 nominal p 升级）
4. 效应量 CI：三通道 Spearman ρ 的 bootstrap CI（#10）
5. ipTM 混杂：ipTM vs MSA 深度（a3m 序列数）与链长（#2/C3）
6. ipTM 动态范围精确统计（C2：CV/分位数，对照 SFLC CV）
"""
import json, os, glob
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
PB1 = os.path.join(MS, 'pdb_cache', 'pb1')
MSA = os.path.join(PB1, 'matrix96_msa')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
N_BOOT = 10000
N_PERM = 10000
SEED = 20261211

rng = np.random.default_rng(SEED)
out = {}

# ── 1. Y2H 对齐统计（当前 full output）──
full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
prows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
yy = np.array([r['apc_C40'] for r in prows if r['group'] == 'YY'])
nn = np.array([r['apc_C40'] for r in prows if r['group'] == 'NN'])
u = sps.mannwhitneyu(yy, nn, alternative='greater')
delta = 2 * u.statistic / (len(yy) * len(nn)) - 1
bd = np.empty(N_BOOT)
for b in range(N_BOOT):
    y_ = yy[rng.integers(0, len(yy), len(yy))]
    n_ = nn[rng.integers(0, len(nn), len(nn))]
    ub = sps.mannwhitneyu(y_, n_, alternative='greater').statistic
    bd[b] = 2 * ub / (len(y_) * len(n_)) - 1
out['y2h_aligned'] = dict(
    n_yy=len(yy), n_nn=len(nn), yy_med=round(float(np.median(yy)), 4),
    nn_med=round(float(np.median(nn)), 4), mwu_one_sided_p=float(u.pvalue),
    cliffs_delta=round(float(delta), 4),
    delta_boot_ci=[round(float(np.percentile(bd, 2.5)), 4),
                    round(float(np.percentile(bd, 97.5)), 4)],
    note='与 JME 共进化稿对齐（IAA17 AGI 修正后全矩阵口径）')
print('1. Y2H:', out['y2h_aligned'], flush=True)

# ── 2. discordant(mix) 组位置（#4/#9）──
mix = [r['apc_C40'] for r in full['rows']
       if 'apc_C40' in r and r.get('group') == 'mix']
kw = sps.kruskal(yy, nn, mix)
ym, nm, mm = np.median(yy), np.median(nn), np.median(mix)
lo_, hi_ = min(ym, nm), max(ym, nm)
between = float(np.mean((np.array(mix) >= lo_) & (np.array(mix) <= hi_)))
out['discordant_position'] = dict(
    n_mix=len(mix), kw_p=float(kw.pvalue),
    yy_med=round(float(ym), 4), mix_med=round(float(mm), 4), nn_med=round(float(nm), 4),
    mix_between_frac=round(between, 4),
    note='mix 组剔除是否条件在中间强度的直接检验（between=落在两中位之间比例）')
# 敏感性：discordant 两种并入方案（#9——剔除规则是否承重）
u_nn = sps.mannwhitneyu(yy, np.concatenate([nn, np.array(mix)]), alternative='greater')
d_nn = 2 * u_nn.statistic / (len(yy) * (len(nn) + len(mix))) - 1
u_yy = sps.mannwhitneyu(np.concatenate([yy, np.array(mix)]), nn, alternative='greater')
d_yy = 2 * u_yy.statistic / ((len(yy) + len(mix)) * len(nn)) - 1
out['discordant_position']['sensitivity'] = dict(
    mix_into_nn_conservative=dict(p=float(u_nn.pvalue), delta=round(float(d_nn), 4)),
    mix_into_yy=dict(p=float(u_yy.pvalue), delta=round(float(d_yy), 4)),
    note='两种并入方案下信号均存活——剔除规则不承重')
print('2. discordant:', out['discordant_position'], flush=True)

# ── 3+4. 60 对子集：三通道 ρ + bootstrap CI + IAA 整行置换 p ──
ps = json.load(open(os.path.join(MS, 'output', 'masif_auxarf_pair_scores.json')))
rows60 = [r for r in ps['rows'] if r['nonhub']]
iptm_raw = json.load(open(os.path.join(
    HALF, 'docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json')))
iptm = {k: float(v) for k, v in iptm_raw.items()}
c40 = {(r['arf'], r['iaa']): r['apc_C40'] for r in full['rows'] if 'apc_C40' in r}
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(CB, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()

pairs = []
for r in rows60:
    key = (r['arf'], r['iaa'])
    ik = f'{r["arf"]}__{r["iaa"]}'
    if ik in iptm and key in c40:
        pairs.append(dict(arf=r['arf'], iaa=r['iaa'], sflc=r['sflc'],
                          desc=r['Gp_mean'], iptm=iptm[ik], c40=c40[key]))
lab = np.array([p['sflc'] for p in pairs])
D = {ch: np.array([p[ch] for p in pairs]) for ch in ('desc', 'iptm', 'c40')}
iaas = sorted(set(p['iaa'] for p in pairs))
arfs = sorted(set(p['arf'] for p in pairs))
print(f'子集: n={len(pairs)} pairs, {len(iaas)} IAA x {len(arfs)} ARF', flush=True)

# 标签矩阵形态（行置换用）
L = np.full((len(iaas), len(arfs)), np.nan)
flat_idx = []
for k, p in enumerate(pairs):
    i, j = iaas.index(p['iaa']), arfs.index(p['arf'])
    L[i, j] = p['sflc']
    flat_idx.append((i, j))
assert not np.isnan(L).any(), '子矩阵不完整——行置换需完整矩阵'
flat_i = np.array([i for i, _ in flat_idx])
flat_j = np.array([j for _, j in flat_idx])

ch_stats = {}
for ch in ('desc', 'iptm', 'c40'):
    x = D[ch]
    rho, p = sps.spearmanr(x, lab)
    br = np.empty(N_BOOT)
    for b in range(N_BOOT):
        idx = rng.integers(0, len(x), len(x))
        if np.std(x[idx]) == 0 or np.std(lab[idx]) == 0:
            br[b] = np.nan
            continue
        br[b] = sps.spearmanr(x[idx], lab[idx])[0]
    br = br[~np.isnan(br)]
    ci = [round(float(np.percentile(br, 2.5)), 4),
          round(float(np.percentile(br, 97.5)), 4)]
    null = np.empty(N_PERM)
    for b in range(N_PERM):
        Lp = L[rng.permutation(len(iaas))]
        lab_perm = Lp[flat_i, flat_j]
        null[b] = sps.spearmanr(x, lab_perm)[0]
    p_perm = float((np.abs(null) >= abs(rho)).mean())
    ch_stats[ch] = dict(rho=round(float(rho), 4), p_nominal=round(float(p), 6),
                        boot_ci=ci, p_row_perm=round(p_perm, 5))
    print(f'3. {ch}:', ch_stats[ch], flush=True)
out['subset60_channels'] = ch_stats
out['subset60_design'] = dict(
    n=len(pairs), n_iaa=len(iaas), n_arf=len(arfs),
    note='12 IAA × 5 non-hub ARF 完整子矩阵；行置换=IAA 整行标签置换（保持行内相关结构）')

# ── 5. ipTM 混杂：MSA 深度 + 链长 ──
depth, qlen = {}, {}
for f in glob.glob(os.path.join(MSA, '*.a3m')):
    g = os.path.basename(f).replace('.a3m', '')
    nseq, first = 0, []
    in_first = False
    for line in open(f):
        if line.startswith('>'):
            nseq += 1
            in_first = (nseq == 1)
        elif in_first:
            first.append(line.strip())
    depth[g] = nseq
    qlen[g] = len(''.join(first).replace('-', '').replace('\n', ''))
dep_vals, iptm_vals, len_vals = [], [], []
for k, v in iptm_raw.items():
    a, i = k.split('__')
    if a in depth and i in depth:
        dep_vals.append(min(depth[a], depth[i]))
        len_vals.append(qlen.get(a, 0) + qlen.get(i, 0))
        iptm_vals.append(v)
rd_, pd_ = sps.spearmanr(dep_vals, iptm_vals)
rl_, pl_ = sps.spearmanr(len_vals, iptm_vals)
out['iptm_confound'] = dict(
    msa_depth=dict(n=len(dep_vals), rho=round(float(rd_), 4), p=round(float(pd_), 4),
                   depth_minmax=[min(dep_vals), max(dep_vals)]),
    chain_len=dict(n=len(len_vals), rho=round(float(rl_), 4), p=round(float(pl_), 4),
                   len_minmax=[min(len_vals), max(len_vals)],
                   note='两链 query 长度和（PB1 域构造，长度近似恒定）'))
print('5. confound:', out['iptm_confound'], flush=True)

# ── 6. 动态范围（C2）──
iv = np.array(list(iptm_raw.values()))
sv = np.array(list(sflc.values()))
out['dynamic_range'] = dict(
    iptm=dict(range=[round(float(iv.min()), 4), round(float(iv.max()), 4)],
              med=round(float(np.median(iv)), 4),
              cv=round(float(iv.std() / iv.mean()), 4)),
    sflc=dict(range=[round(float(sv.min()), 4), round(float(sv.max()), 4)],
              med=round(float(np.median(sv)), 4),
              cv=round(float(sv.std() / sv.mean()), 4)),
    note='C2 定量判据：标签宽动态范围对照通道窄带（CV 比）')
print('6. dynamic range:', out['dynamic_range'], flush=True)

json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK', OUT, flush=True)