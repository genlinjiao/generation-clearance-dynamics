#!/usr/bin/env python3
"""y2h_block_permutation.py — Y2H 431 对块置换检验（notes r3 #5/#10/#12 处置）。

设计：Y2H concordant 431 对（YY 133 / NN 298）跨 19 ARF × 29 IAA 非矩形。
两种块置换 null（保持块内相关结构，破坏标签-得分关联）：
  A. IAA 块置换：29 个 IAA 块的标签向量整块换位（非矩形：连接块标签序列，
     打乱块序，按原块大小重新切割填充）
  B. ARF 块置换：同法按 19 个 ARF 块
统计量：Cliff's δ（等价 MWU one-sided）。报告置换 p + null 分布分位数（#9）。
附：标签一致性 67 对的 bootstrap CI + IAA 块置换 p（#11）。
"""
import json, os
import numpy as np
from scipy import stats as sps

HALF = '/Users/jiaogenlin/Projects/ai-half'
CB = os.path.join(HALF, 'scene_mathematics/extended/computational_botany')
MS = os.path.join(HALF, 'scene_mathematics/extended/molecular_scene')
OUT = os.path.join(MS, 'output', 'channel_notes_sup_analysis.json')
N_PERM = 10000
SEED = 20261211

rng = np.random.default_rng(SEED)
full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'cogene_auxarf_full_output.json')))
rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
score = np.array([r['apc_C40'] for r in rows])
lab = np.array([1 if r['group'] == 'YY' else 0 for r in rows])
iaa = np.array([r['iaa'] for r in rows])
arf = np.array([r['arf'] for r in rows])
print(f'Y2H concordant: n={len(rows)} YY={lab.sum()} NN={(1-lab).sum()} '
      f'IAA blocks={len(set(iaa))} ARF blocks={len(set(arf))}', flush=True)


def cliffs_delta(y, x):
    uy = np.concatenate([y, x])
    ranks = sps.rankdata(uy)
    U = ranks[:len(y)].sum() - len(y) * (len(y) + 1) / 2
    return 2 * U / (len(y) * len(x)) - 1


def delta_from(lab_):
    return cliffs_delta(score[lab_ == 1], score[lab_ == 0])


delta_obs = delta_from(lab)
res = dict(n=len(rows), n_yy=int(lab.sum()), n_nn=int((1 - lab).sum()),
           delta_obs=round(float(delta_obs), 4))
for name, blocks in (('iaa_block', iaa), ('arf_block', arf)):
    null = np.empty(N_PERM)
    uniq = sorted(set(blocks))
    seqs = [lab[blocks == b] for b in uniq]
    sizes = [len(s) for s in seqs]
    cuts = np.cumsum(sizes)[:-1]
    for i in range(N_PERM):
        order = rng.permutation(len(uniq))
        concat = np.concatenate([seqs[j] for j in order])
        lab_p = np.split(concat, cuts)
        # 重新拼接回原块位置
        lab_perm = np.empty_like(lab)
        for j, b in enumerate(uniq):
            lab_perm[blocks == b] = lab_p[j]
        null[i] = delta_from(lab_perm)
    p_perm = float((null >= delta_obs).mean())
    res[name] = dict(
        p_perm=round(p_perm, 5),
        null_q=[round(float(np.percentile(null, q)), 4) for q in (2.5, 50, 97.5)],
        null_abs_q95=round(float(np.percentile(np.abs(null), 95)), 4))
    print(f'{name}: delta_obs={delta_obs:.4f} p_perm={p_perm:.5f} '
          f'null q[2.5,50,97.5]={res[name]["null_q"]}', flush=True)

# ── 标签一致性 67 对（#11）──
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(CB, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()
grp = {(r['arf'], r['iaa']): r['group'] for r in rows}
ov = [(lab_, sflc[(a, i)], i) for (a, i), lab_ in
      [((r['arf'], r['iaa']), 1 if r['group'] == 'YY' else 0) for r in rows]
      if (a, i) in sflc]
ov_lab = np.array([x[0] for x in ov])
ov_sflc = np.array([x[1] for x in ov])
ov_iaa = np.array([x[2] for x in ov])
r_pb, p_pb = sps.pointbiserialr(ov_lab, ov_sflc)
# bootstrap CI
br = np.empty(N_PERM)
for b in range(N_PERM):
    idx = rng.integers(0, len(ov), len(ov))
    if np.std(ov_lab[idx]) == 0:
        br[b] = np.nan
        continue
    br[b] = sps.pointbiserialr(ov_lab[idx], ov_sflc[idx])[0]
br = br[~np.isnan(br)]
# IAA 块置换 p
uniq = sorted(set(ov_iaa))
seqs = [np.column_stack([ov_lab[ov_iaa == b], ov_sflc[ov_iaa == b]]) for b in uniq]
sizes = [len(s) for s in seqs]
cuts = np.cumsum(sizes)[:-1]
null_pb = np.empty(N_PERM)
for i in range(N_PERM):
    order = rng.permutation(len(uniq))
    concat = np.concatenate([seqs[j] for j in order])
    lab_perm = np.split(concat[:, 0], cuts)
    lp = np.empty_like(ov_lab)
    for j, b in enumerate(uniq):
        lp[ov_iaa == b] = lab_perm[j]
    null_pb[i] = sps.pointbiserialr(lp, ov_sflc)[0]
p_pb_perm = float((np.abs(null_pb) >= abs(r_pb)).mean())
res['label_agreement_67'] = dict(
    n=len(ov), pointbiserial=round(float(r_pb), 4),
    boot_ci=[round(float(np.percentile(br, 2.5)), 4),
             round(float(np.percentile(br, 97.5)), 4)],
    p_iaa_block_perm=round(p_pb_perm, 5),
    note='两强标签一致性：67 对交集（SFLC 96 ∩ Y2H concordant）')
print('label agreement:', res['label_agreement_67'], flush=True)

out = json.load(open(OUT))
out['y2h_block_perm'] = res
json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
print('OK updated', OUT, flush=True)
