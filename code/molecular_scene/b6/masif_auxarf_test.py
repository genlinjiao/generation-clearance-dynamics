#!/usr/bin/env python3
"""masif_auxarf_test.py — b6: 强标签×结构通道（冻结 masif_auxarf_freeze.json 字面执行）。

MaSIF 式补丁描述子（B5 同参 11 维）× IAA-ARF C40/PB1 窗口 → 补丁级对级分数 →
H1 SFLC 定量 / H2 Piya 二分。结构源=AF v6 单体（无复合物，分布代理如实）。"""
import json, os, sys
import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from masif_v5 import parse_atoms_v5, surface_points

CB = '/Users/jiaogenlin/Projects/ai-half/scene_mathematics/extended/computational_botany'
AUX = os.path.join(CB, 'output', 'cogene_auxarf')
AFD = os.path.join(AUX, 'af_models')
ARFS = ['ARF1', 'ARF4', 'ARF5', 'ARF6', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
IAAS = ['IAA1', 'IAA3', 'IAA6', 'IAA7', 'IAA9', 'IAA12', 'IAA13', 'IAA14',
        'IAA17', 'IAA18', 'IAA19', 'IAA28']
NONHUB = ['ARF1', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
# H2 需要全部 Piya 面板蛋白的补丁（48 个）——从 full_gene_list 读
_full = json.load(open(os.path.join(CB, 'output', 'cogene_auxarf', 'full_gene_list.json')))
ALL_GENES = sorted(set(_full['ARF']) | set(_full['IAA']))
FEATS = ['x_rel', 'y_rel', 'z_rel', 'normal_z', 'neigh_dist_mean', 'neigh_dist_std',
         'eC', 'eN', 'eO', 'eS', 'shell_density']

def window_patches(path):
    """AF 单体 → C40 窗口补丁集合（B5 同参 9Å 聚类+11 维描述子）。"""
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
    for pi, idx in enumerate(patches):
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
        rows.append([float(np.mean(agg[fn])) for fn in FEATS])
    if not rows:
        return None
    return np.array(rows)  # (n_patch, 11)

def main():
    genes = ALL_GENES  # 全部 48 蛋白（H2 需要 Piya 面板全覆盖）
    patches = {}
    for g in genes:
        p = os.path.join(AFD, f'AF-{g}.pdb')
        if not os.path.exists(p):
            continue
        try:
            r = window_patches(p)
            if r is not None:
                patches[g] = r
        except Exception as e:
            print(f'{g} 提取失败: {e}', flush=True)
    print(f'补丁提取覆盖: {len(patches)}/{len(genes)}', flush=True)

    # 合并 z-score
    allv = np.vstack(list(patches.values()))
    mu, sd = allv.mean(0), allv.std(0) + 1e-9
    zp = {g: (P - mu) / sd for g, P in patches.items()}

    def gp_scores(ga, gb):
        A, B = zp[ga], zp[gb]
        d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
        mn = float(d.min())
        top3 = float(np.sort(d.ravel())[:3].mean())
        return mn, float(d.mean()), top3, min(A.shape[0], B.shape[0])

    # ── H1: SFLC 定量（96 对）──
    sys.path.insert(0, CB)
    sys.path.insert(0, os.path.join(CB, 'extended', 'computational_botany'))
    sys.path.insert(0, CB)
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'b3b', os.path.join(CB, 'b3b_sflc_test.py'))
    b3b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b3b)
    sflc = b3b.parse_s1()

    rows1 = []
    for (arf, iaa), lab in sflc.items():
        if arf in patches and iaa in patches:
            mn, mean, t3, _ = gp_scores(arf, iaa)
            rows1.append(dict(arf=arf, iaa=iaa, sflc=lab,
                              Gp_min=mn, Gp_mean=mean, Gp_top3=t3))
    nh1 = [r for r in rows1 if r['arf'] in NONHUB]
    out = dict(n_sflc=len(rows1), n_nonhub=len(nh1))
    for gk in ('Gp_min', 'Gp_mean', 'Gp_top3'):
        rho, p = sps.spearmanr([r[gk] for r in nh1], [r['sflc'] for r in nh1])
        ar = abs(rho)
        verdict = ('DETECTED' if ar >= 0.25 and p < 0.05 else
                   'WEAK' if ar >= 0.15 else 'NOT-DETECTED')
        out[f'H1_{gk}'] = dict(n=len(nh1), rho=round(float(rho), 4),
                               p=round(float(p), 6), verdict=verdict)
        print(f'H1 {gk}: rho={rho:+.4f} p={p:.4g} n={len(nh1)} -> {verdict}', flush=True)

    # ── H2: Piya YY/NN（non-hub 层）──
    full = json.load(open(os.path.join(AUX, 'cogene_auxarf_full_output.json')))
    prows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
    nh2, ex2 = [], 0
    for r in prows:
        a, b = r['arf'], r['iaa']
        if r['arf'] in NONHUB and a in patches and b in patches:
            mn, mean, t3, _ = gp_scores(a, b)
            nh2.append(dict(y=1 if r['group'] == 'YY' else 0, Gp_min=mn,
                            Gp_mean=mean, Gp_top3=t3))
        elif r['arf'] in NONHUB:
            ex2 += 1
    out['H2_nonhub'] = dict(n=len(nh2), yy=sum(x['y'] for x in nh2),
                            excluded_missing=ex2)
    if len(nh2) > 20:
        for gk in ('Gp_min', 'Gp_mean', 'Gp_top3'):
            yy = [x[gk] for x in nh2 if x['y'] == 1]
            nn = [x[gk] for x in nh2 if x['y'] == 0]
            if len(yy) < 5 or len(nn) < 5:
                out[f'H2_{gk}'] = dict(note='层内样本<5 悬置', n_yy=len(yy), n_nn=len(nn))
                continue
            p = sps.mannwhitneyu(yy, nn, alternative='two-sided').pvalue
            out[f'H2_{gk}'] = dict(yy_med=round(float(np.median(yy)), 4),
                                   nn_med=round(float(np.median(nn)), 4),
                                   p=round(float(p), 6))
            print(f'H2 {gk}: yy={np.median(yy):.4f} nn={np.median(nn):.4f} p={p:.4g}', flush=True)

    # 窗口大小混淆检查（Gp_min vs 补丁数差）
    wsz = {g: len(patches[g]) for g in patches}
    wdiff = [abs(wsz[r['arf']] - wsz[r['iaa']]) for r in nh1]
    gmin = [r['Gp_min'] for r in nh1]
    rw, pw_ = sps.spearmanr(wdiff, gmin)
    out['confound_patchcount'] = dict(spearman=round(float(rw), 4), p=round(float(pw_), 6))
    print('窗口补丁数差混淆: rho=', round(rw, 4), 'p=', round(pw_, 4), flush=True)

    # 四格收口判定
    detected = any(out[f'H1_{gk}']['verdict'] == 'DETECTED'
                   for gk in ('Gp_min', 'Gp_mean', 'Gp_top3'))
    out['four_cell'] = dict(strong_label_x_structure=('POSITIVE' if detected else 'NEGATIVE'),
                            closure=('四格矩阵完整（强标签×结构=阳性）'
                                     if detected else
                                     '结构通道在强标签下仍阴性=粒度边界第二次确认（与 B5 同构）'))
    print('四格判定:', out['four_cell'], flush=True)
    json.dump(out, open(os.path.join(HERE, 'output', 'masif_auxarf_output.json'), 'w'),
              ensure_ascii=False, indent=1)
    print('OK masif_auxarf_output.json', flush=True)

if __name__ == '__main__':
    main()
