#!/usr/bin/env python3
"""b6b_multidim_test.py — 结构通道多维化升级（冻结 b6b_multidim_freeze.json 字面执行）。

15 维 = 11 base（b6）+ 4 曲率（Tier2 principal_curvature）。
J1 逐维承载分解 / J2 曲率增益 / J3 方向一致性。

【勘误 2026-12-13】4 个曲率维度来自未校准的估计器 masif_mads_tier2.principal_curvature
(见该函数说明)。"曲率增益"与 si_mean 承载维已撤回: 换成校准过的估计器后 15 维合并
rho=-0.360, 低于 11 维 -0.435; 新曲率各维 |rho| 不超过 0.08。依据:
output/geom_gap_test1_output.json 与 output/geom_gap_old_estimator_check.json。
本脚本保留只为复现历史输出; 11 维读数不受此勘误影响。"""
import json, os, sys, importlib.util
import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from masif_v5 import parse_atoms_v5, surface_points
from masif_mads_tier2 import principal_curvature, KNN

CB = '/Users/jiaogenlin/Projects/ai-half/scene_mathematics/extended/computational_botany'
AUX = os.path.join(CB, 'output', 'cogene_auxarf')
AFD = os.path.join(AUX, 'af_models')
ARFS = ['ARF1', 'ARF4', 'ARF5', 'ARF6', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
IAAS = ['IAA1', 'IAA3', 'IAA6', 'IAA7', 'IAA9', 'IAA12', 'IAA13', 'IAA14',
        'IAA17', 'IAA18', 'IAA19', 'IAA28']
NONHUB = ['ARF1', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
FEATS = ['x_rel', 'y_rel', 'z_rel', 'normal_z', 'neigh_dist_mean', 'neigh_dist_std',
         'eC', 'eN', 'eO', 'eS', 'shell_density']
CURV = ['si_mean', 'abs_si_mean', 'curv_mag_mean', 'frac_flat']
ALL15 = FEATS + CURV

def window_patches15(path):
    atoms = parse_atoms_v5(path)
    if len(atoms) < 100:
        return None
    L = max(a[2][1] for a in atoms)
    lo_r = int(L * 0.60) + 1
    atoms_w = [a for a in atoms if a[2][1] >= lo_r]
    if len(atoms_w) < 50:
        return None
    sp, sn, sa = surface_points(atoms_w)
    if sp is None or len(sp) < 50:
        return None
    tree_a = cKDTree(np.array([a[0] for a in atoms_w]))
    tree_sp = cKDTree(sp)
    si_arr, cmag_arr = principal_curvature(sp, tree_sp)
    remaining = set(range(len(sp)))
    patches = []
    order = list(range(len(sp)))
    np.random.seed(0)
    np.random.shuffle(order)
    for j in order:
        if j not in remaining:
            continue
        idx = [i for i in tree_sp.query_ball_point(sp[j], 9.0) if i in remaining]
        if len(idx) < 4:
            remaining.difference_update(idx)
            continue
        patches.append(idx)
        remaining.difference_update(idx)
    rows = []
    for idx in patches:
        center = sp[idx[len(idx) // 2]]
        agg = {fn: [] for fn in FEATS}
        for si in idx:
            a0 = atoms_w[sa[si]][0]
            rel = sp[si] - center
            dd, _ = tree_a.query(a0.reshape(1, -1), k=7)
            nb = tree_a.query_ball_point(a0, 6.0)
            els = [atoms_w[j][1] for j in nb]
            n = max(1, len(els))
            f = [rel[0], rel[1], rel[2], sn[si][2], float(dd[0][1:].mean()),
                 float(dd[0][1:].std()), els.count('C') / n, els.count('N') / n,
                 els.count('O') / n, els.count('S') / n, len(nb) / 100.0]
            for fn, fv in zip(FEATS, f):
                agg[fn].append(fv)
        siv = si_arr[idx]; cmv = cmag_arr[idx]
        row = [float(np.mean(agg[fn])) for fn in FEATS]
        row += [float(np.mean(siv)), float(np.mean(np.abs(siv))),
                float(np.mean(cmv)), float(np.mean(np.abs(siv) < 0.25))]
        rows.append(row)
    if not rows:
        return None
    return np.array(rows)  # (n_patch, 15)

def main():
    spec = importlib.util.spec_from_file_location(
        'b3b', os.path.join(CB, 'b3b_sflc_test.py'))
    b3b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b3b)
    sflc = b3b.parse_s1()

    patches = {}
    for g in ARFS + IAAS:
        p = os.path.join(AFD, f'AF-{g}.pdb')
        if os.path.exists(p):
            try:
                r = window_patches15(p)
                if r is not None and r.shape[0] >= 3:
                    patches[g] = r
            except Exception as e:
                print(f'{g} 失败: {e}', flush=True)
    print(f'15 维补丁覆盖: {len(patches)}/20', flush=True)

    allv = np.vstack(list(patches.values()))
    mu, sd = allv.mean(0), allv.std(0) + 1e-9
    zp = {g: (P - mu) / sd for g, P in patches.items()}

    def gp_mean_dim(ga, gb, dims):
        A, B = zp[ga][:, dims], zp[gb][:, dims]
        return float(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2).mean())

    nh = []
    for (arf, iaa), lab in sflc.items():
        if arf in NONHUB and arf in patches and iaa in patches:
            nh.append(dict(arf=arf, iaa=iaa, sflc=lab))
    print(f'non-hub 评估对: {len(nh)}', flush=True)

    per_dim = {}
    for di, fn in enumerate(ALL15):
        vals = [gp_mean_dim(r['arf'], r['iaa'], [di]) for r in nh]
        rho, p = sps.spearmanr(vals, [r['sflc'] for r in nh])
        per_dim[fn] = dict(rho=round(float(rho), 4), p=round(float(p), 6))
        print(f'  {fn}: rho={rho:+.4f} p={p:.4g}', flush=True)

    # BH 校正
    items = sorted(per_dim.items(), key=lambda kv: kv[1]['p'])
    m = len(items)
    prev = 1.0
    bh_sig = []
    for rank_i, (fn, st) in enumerate(reversed(items)):
        rank = m - rank_i
        crit = 0.05 * rank / m
        adj = min(prev, st['p'] * m / rank)
        prev = adj
        st['p_bh'] = round(adj, 6)
        if adj < 0.05:
            bh_sig.append(fn)
    for fn, st in per_dim.items():
        st['p_bh'] = round(next(v['p_bh'] for k, v in items if k == fn) if fn in dict(items) else 1.0, 6)
    # 简化: 从 items 重建映射
    bh_map = {fn: st['p_bh'] for fn, st in items}
    for fn, st in per_dim.items():
        st['p_bh'] = bh_map.get(fn, 1.0)
        st['sig_bh'] = st['p_bh'] < 0.05

    # 合并分数
    def gp_mean_merged(ga, gb, dims):
        return gp_mean_dim(ga, gb, dims)
    dims11 = list(range(11))
    dims15 = list(range(15))
    v11 = [gp_mean_merged(r['arf'], r['iaa'], dims11) for r in nh]
    v15 = [gp_mean_merged(r['arf'], r['iaa'], dims15) for r in nh]
    labs = [r['sflc'] for r in nh]
    rho11, p11 = sps.spearmanr(v11, labs)
    rho15, p15 = sps.spearmanr(v15, labs)
    merged = dict(rho_11dim=round(float(rho11), 4), p_11=round(float(p11), 8),
                  rho_15dim=round(float(rho15), 4), p_15=round(float(p15), 8),
                  curvature_gain=bool(abs(rho15) > abs(rho11)))
    print('合并: 11 维 ρ=', round(rho11, 4), '| 15 维 ρ=', round(rho15, 4),
          '| 曲率增益:', merged['curvature_gain'], flush=True)

    carriers = [fn for fn, st in per_dim.items() if abs(st['rho']) >= 0.25 and st['p_bh'] < 0.05]
    verdict = dict(J1_carriers=carriers,
                   J1_detected=bool(len(carriers) >= 3),
                   J2_curvature_gain=merged['curvature_gain'])
    out = dict(freeze='b6b_multidim_freeze.json', n=len(nh),
               per_dim=per_dim, merged=merged, verdict=verdict,
               rows=nh)
    json.dump(out, open(os.path.join(HERE, 'output', 'b6b_multidim_output.json'), 'w'),
              ensure_ascii=False, indent=1)
    print('判定:', json.dumps(verdict, ensure_ascii=False), flush=True)
    print('OK b6b_multidim_output.json', flush=True)

if __name__ == '__main__':
    main()
