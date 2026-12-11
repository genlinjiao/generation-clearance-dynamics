#!/usr/bin/env python3
"""sup_analysis_r2b.py — r2 补充分析第 5/6 项（MSA 路径修正补跑）+ discordant 敏感性。"""
import json, os, glob
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
MSA = os.path.join(MS, 'pdb_cache', 'pb1', 'matrix96_msa')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')

out = json.load(open(OUT))
iptm_raw = json.load(open(os.path.join(
    HALF, 'docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json')))

# ── 5. ipTM 混杂：MSA 深度 + 链长 ──
depth, qlen = {}, {}
for f in glob.glob(os.path.join(MSA, '*.a3m')):
    g = os.path.basename(f).replace('.a3m', '')
    nseq, first, in_first = 0, [], False
    for line in open(f):
        if line.startswith('>'):
            nseq += 1
            in_first = (nseq == 1)
        elif in_first:
            first.append(line.strip())
    depth[g] = nseq
    qlen[g] = len(''.join(first))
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
                   note='两链 query 长度和（PB1 域构造）'),
    n_msa_files=len(depth))
print('5. confound:', json.dumps(out['iptm_confound']), flush=True)

# ── 6. 动态范围（C2）──
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(CB, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()
iv = np.array(list(iptm_raw.values()))
sv = np.array(list(sflc.values()))
out['dynamic_range'] = dict(
    iptm=dict(range=[round(float(iv.min()), 4), round(float(iv.max()), 4)],
              med=round(float(np.median(iv)), 4), iqr=[round(float(np.percentile(iv, 25)), 4), round(float(np.percentile(iv, 75)), 4)],
              cv=round(float(iv.std() / iv.mean()), 4)),
    sflc=dict(range=[round(float(sv.min()), 4), round(float(sv.max()), 4)],
              med=round(float(np.median(sv)), 4),
              cv=round(float(sv.std() / sv.mean()), 4)),
    note='C2 定量判据：标签宽动态范围（CV 1.41，跨约 3 个数量级）对照通道窄带')
print('6. dynamic range:', json.dumps(out['dynamic_range']), flush=True)

# ── 7. discordant 敏感性（#9）──
full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
rows = [r for r in full['rows'] if 'apc_C40' in r]
yy = np.array([r['apc_C40'] for r in rows if r['group'] == 'YY'])
nn = np.array([r['apc_C40'] for r in rows if r['group'] == 'NN'])
mix = np.array([r['apc_C40'] for r in rows if r['group'] == 'mix'])
u = sps.mannwhitneyu(yy, np.concatenate([nn, mix]), alternative='greater')
d = 2 * u.statistic / (len(yy) * (len(nn) + len(mix))) - 1
u2 = sps.mannwhitneyu(np.concatenate([yy, mix]), nn, alternative='greater')
d2 = 2 * u2.statistic / ((len(yy) + len(mix)) * len(nn)) - 1
out['discordant_position']['sensitivity'] = dict(
    mix_into_nn_conservative=dict(p=float(u.pvalue), delta=round(float(d), 4)),
    mix_into_yy=dict(p=float(u2.pvalue), delta=round(float(d2), 4)),
    note='discordant 119 对两种并入方案下信号均存活（delta 0.25-0.26）——剔除规则不承重')
print('7. sensitivity:', json.dumps(out['discordant_position']['sensitivity']), flush=True)

json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK updated', OUT, flush=True)
