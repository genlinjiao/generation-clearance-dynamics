#!/usr/bin/env python3
"""masif_mads_tier2.py — B5 Tier2: 点云离散主曲率+shape index 检验（冻结 v3）。

复用 masif_mads_test.py 的界面定义与补丁聚类；新增每表面点离散主曲率
（k=12 近邻局部二次曲面拟合→Hessian 特征值）→ 4 维补丁特征 MWU+BH。
输出: masif_mads_tier2_output.json

【勘误 2026-12-13】本脚本的曲率读数与 TIER2-NEGATIVE 判定的依据已失效。
principal_curvature 用 p/|p|（相对坐标原点的方向）代替表面法向: 形状指数只取 ±1,
结果随结构平移而变(平移后 37–45% 的补丁凸凹号翻转, 曲率幅值与原值相关 0.06–0.11),
幅值中位 1.3–1.5 /Å 物理不可能。校准过的替代: geom_gap_common.curvature_normals
(解析面上精确, 平移不变)。依据: output/geom_gap_old_estimator_check.json 与
output/geom_gap_test1_output.json。本脚本保留只为复现历史输出, 其输出不构成几何测量。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from masif_v5 import parse_atoms_v5, surface_points

HERE = os.path.dirname(os.path.abspath(__file__))
STRUCTS = {'SEP3': os.path.join(HERE, 'pdb_cache', '4OX0.pdb'),
           'AG': os.path.join(HERE, 'pdb_cache', '8CRA.pdb')}
OUT = os.path.join(HERE, 'output', 'masif_mads_tier2_output.json')
KNN = 12

def principal_curvature(sp, tree):
    """每表面点离散主曲率（局部二次曲面拟合，切平面坐标系）

    【勘误 2026-12-13，勿作几何测量使用】切平面是用 nvec = sp[j]/|sp[j]| 建的，
    那是表面点相对坐标原点的方向，不是表面法向。后果：返回的 si 只取 -1 或 +1
    （abs(si) 恒为 1）；把结构平移 (60, 25, -40) Å 后，37–45% 的补丁凸凹号翻转，
    cmag 与原值的相关只有 0.06–0.11；cmag 中位 1.3–1.5 /Å，物理上不可能。
    平移不变的替代：geom_gap_common.curvature_normals（传入表面点与解析法向）。
    证据：output/geom_gap_old_estimator_check.json。本函数只为复现历史输出而保留。"""
    n = len(sp)
    si_arr = np.zeros(n); cmag_arr = np.zeros(n)
    for j in range(n):
        dd, jj = tree.query(sp[j], k=KNN + 1)
        nb = jj[1:]  # 排除自身
        pts = sp[nb] - sp[j]
        # 局部切平面坐标：法向 n（=从原子指向外的单位向量近似），切向基
        nvec = sp[j] / (np.linalg.norm(sp[j]) + 1e-12)
        t1 = np.cross(nvec, [0, 0, 1.0])
        if np.linalg.norm(t1) < 1e-6:
            t1 = np.cross(nvec, [0, 1.0, 0])
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(nvec, t1)
        loc = np.stack([pts @ t1, pts @ t2, pts @ nvec], axis=1)
        x, y, z = loc[:, 0], loc[:, 1], loc[:, 2]
        A = np.stack([x*x, y*y, x*y, x, y, np.ones_like(x)], axis=1)
        try:
            coef, *_ = np.linalg.lstsq(A, z, rcond=None)
            a, b, c = coef[0], coef[1], coef[2]
            H = np.array([[2*a, c], [c, 2*b]])
            ev = np.linalg.eigvalsh(H)
            k1, k2 = float(ev[0]), float(ev[1])
            s = (2/np.pi) * np.arctan2(k1 + k2, k1 - k2)
            si_arr[j] = np.clip(s, -1, 1)
            cmag_arr[j] = float(np.hypot(k1, k2))
        except Exception:
            pass
    return si_arr, cmag_arr

def main():
    results = {}
    for tag, path in STRUCTS.items():
        print(f'\n== {tag} ==', flush=True)
        atoms = parse_atoms_v5(path)
        resn_by_chain = {}
        for a in atoms:
            resn_by_chain.setdefault(a[2][0], set()).add(a[3])
        dna_chains = set(ch for ch, names in resn_by_chain.items()
                         if sum(1 for n in names if n in 'ABCDEFGHIKLMNPQRSTVWXYZ') < len(names)*0.5)
        atoms_p = [a for a in atoms if a[2][0] not in dna_chains]
        sp, sn, sa = surface_points(atoms_p)

        chains = sorted(set(a[2][0] for a in atoms_p))
        interface_res = set()
        tree_by_ch = {c: cKDTree(np.array([a[0] for a in atoms_p if a[2][0] == c])) for c in chains}
        for c1 in chains:
            for c2 in chains:
                if c1 >= c2:
                    continue
                idx1 = [j for j, a in enumerate(atoms_p) if a[2][0] == c1]
                t1c = tree_by_ch[c1]; t2c = tree_by_ch[c2]
                pairs = t1c.query_ball_tree(t2c, 4.5)
                for j1, hits in enumerate(pairs):
                    if hits:
                        interface_res.add(atoms_p[idx1[j1]][2])

        pt_int = np.array([atoms_p[sa[sa_j]][2] in interface_res for sa_j in range(len(sp))])

        # 曲率
        tree_sp = cKDTree(sp)
        si_arr, cmag_arr = principal_curvature(sp, tree_sp)

        # 补丁聚类
        remaining = set(range(len(sp)))
        patches = []
        order = list(range(len(sp)))
        rng = np.random.RandomState(0); rng.shuffle(order)
        for j in order:
            if j not in remaining:
                continue
            idx = tree_sp.query_ball_point(sp[j], 9.0)
            idx = [i for i in idx if i in remaining]
            if len(idx) < 4:
                for i in idx:
                    remaining.discard(i)
                continue
            patches.append(idx)
            for i in idx:
                remaining.discard(i)
        print(f'  补丁数: {len(patches)}')

        feat_names = ['si_mean', 'abs_si_mean', 'curv_mag_mean', 'frac_flat']
        patch_rows = []
        for pi, idx in enumerate(patches):
            n_int = sum(1 for i in idx if pt_int[i])
            grp = 'interface' if n_int/len(idx) >= 0.5 else 'non-interface'
            siv = si_arr[idx]; cmv = cmag_arr[idx]
            row = dict(patch=pi, group=grp, n_pts=len(idx),
                       si_mean=round(float(np.mean(siv)), 4),
                       abs_si_mean=round(float(np.mean(np.abs(siv))), 4),
                       curv_mag_mean=round(float(np.mean(cmv)), 5),
                       frac_flat=round(float(np.mean(np.abs(siv) < 0.25)), 3))
            patch_rows.append(row)

        # MWU 单侧（界面更低 = less）+ BH
        pvals = {}
        for fn in feat_names:
            a = [r[fn] for r in patch_rows if r['group'] == 'interface' and fn in r]
            b = [r[fn] for r in patch_rows if r['group'] == 'non-interface' and fn in r]
            if len(a) < 5 or len(b) < 5:
                continue
            u, p = sps.mannwhitneyu(a, b, alternative='less')
            pvals[fn] = float(p)
        m = len(pvals)
        order_pv = sorted(pvals.items(), key=lambda kv: kv[1])
        bh_sig, passed = [], True
        for rank_i, (fn, p) in enumerate(order_pv):
            crit = 0.05 * (rank_i + 1) / m
            if p <= crit:
                bh_sig.append(fn)
            else:
                break
        med_int = {fn: float(np.median([r[fn] for r in patch_rows
                    if r['group'] == 'interface' and fn in r])) for fn in feat_names}
        med_non = {fn: float(np.median([r[fn] for r in patch_rows
                    if r['group'] == 'non-interface' and fn in r])) for fn in feat_names}
        results[tag] = dict(n_patches=len(patch_rows),
                            n_interface_patches=sum(1 for r in patch_rows if r['group'] == 'interface'),
                            medians_interface=med_int, medians_noninterface=med_non,
                            pvals={k: round(v, 6) for k, v in pvals.items()},
                            bh_significant=bh_sig, patch_rows=patch_rows)

    k4 = all('abs_si_mean' in results[t]['bh_significant'] for t in results)
    k5 = all('curv_mag_mean' in results[t]['bh_significant'] for t in results)
    verdict = ('PASS-tier2' if k4 and k5 else
               'PARTIAL-K4' if k4 else
               'PARTIAL-K5' if k5 else
               'TIER2-NEGATIVE')
    sig_common = set(results['SEP3']['bh_significant']) & set(results['AG']['bh_significant'])
    final = dict(date='2026-12-09', freeze='masif_mads_freeze_tier2.json',
                 verdict=verdict, K4_both=k4, K5_both=k5,
                 bh_common=sorted(sig_common),
                 three_tier_final=('MADS 界面在点云可导出特征全谱内无可检出指纹' if
                                   verdict == 'TIER2-NEGATIVE' else
                                   '曲率维度可检出界面指纹'),
                 structures=results)
    json.dump(final, open(OUT, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    print(f'\nverdict: {verdict} | K4 扁平双结构: {k4} | K5 曲率幅值双结构: {k5} | BH 共同显著: {sorted(sig_common)}')
    for tag in results:
        print(f"  {tag}: BH {results[tag]['bh_significant']} | med 界面 {results[tag]['medians_interface']}")

if __name__ == '__main__':
    main()
