#!/usr/bin/env python3
"""b4_hybrid.py — B4 混合特异性管线（冻结 b4_hybrid_freeze.json 字面执行）。

通道1 共进化: apc_C40（cogene_auxarf_full_output.json 已有）
通道2 几何: AF v6 模型 C40 窗口表面 5 维特征（SR 92 探针）→ 对级距离 G3
混合: [z(coev), z(G3)] LogisticRegression 5 折分层 CV → AUROC 对比
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AUX = os.path.join(HERE, 'output', 'cogene_auxarf')
MADS = os.path.normpath(os.path.join(HERE, '..', 'molecular_scene'))
sys.path.insert(0, MADS)

# 冻结常量
SEED = 20261209
C_LO, C_HI = 0.60, 1.00

KD = dict(I=4.5, V=4.2, L=3.8, F=2.8, C=2.5, M=1.9, A=1.8, G=-0.4, T=-0.7, S=-0.8,
          W=-0.9, Y=-1.3, P=-1.6, H=-3.2, E=-3.5, Q=-3.5, D=-3.5, N=-3.5, K=-3.3, R=-4.5)
CHARGE = dict(D=-1.0, E=-1.0, K=1.0, R=1.0)
DONOR_AA = set('RK NQSTYWH'.replace(' ', ''))
ACCEPT_AA = set('DENQSTYHC')

def read_af_pdb(path):
    atoms = []  # (xyz, resnum, aa1, bfac, element)
    aa3map = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
              'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
              'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V',
              'ASX':'D','GLX':'E','UNK':'X'}
    with open(path) as f:
        for ln in f:
            if ln.startswith('ATOM'):
                el = ln[76:78].strip().upper()
                if el not in ('C', 'N', 'O', 'S'):
                    continue
                aa3 = aa3map.get(ln[17:20].strip(), 'X')
                atoms.append((
                    (float(ln[30:38]), float(ln[38:46]), float(ln[46:54])),
                    int(ln[22:26]), aa3, float(ln[60:66]), el))
    return atoms

def sr_surface_local(atoms):
    """向量化 SR——复用 masif_v5.surface_points（KD-tree k=8，0.2s 级/蛋白）。
    输入 5 元组 atoms，内部转 (xyz, element)。返回 (sp, sn, sa)。"""
    sys.path.insert(0, os.path.join(HERE, '..', 'molecular_scene'))
    from masif_v5 import surface_points
    pairs = [(a[0], a[4]) for a in atoms]
    sp, sn, sa = surface_points(pairs)
    if sp is None:
        raise ValueError('no surface points')
    return sp, sn, sa

def window_feats(path):
    """AF 模型 → C40 窗口表面 5 维特征均值 + 窗口 pLDDT 中位。"""
    atoms = read_af_pdb(path)
    if len(atoms) < 100:
        return None
    resnums = [a[1] for a in atoms]
    L = max(resnums)  # AF 残基号 1..L
    lo_r, hi_r = int(L * C_LO) + 1, L
    sp, sn, sa = sr_surface_local(atoms)
    # 窗口表面点 = 所属原子残基号在窗口内
    win_mask = np.array([lo_r <= atoms[j][1] <= hi_r for j in sa])
    if win_mask.sum() < 50:
        return None
    spw = sp[win_mask]
    kd_v, ch_v, do_v, ac_v, bf_v = [], [], [], [], []
    for j in np.where(win_mask)[0]:
        ai = sa[j]; _, rn, aa1, bf, el = atoms[ai]
        pass  # aa1 已在解包中取得
        kd_v.append(KD.get(aa1, 0.0))
        ch_v.append(CHARGE.get(aa1, 0.0))
        do_v.append(1.0 if aa1 in DONOR_AA else 0.0)
        ac_v.append(1.0 if aa1 in ACCEPT_AA else 0.0)
        bf_v.append(bf)
    # 壳密度：表面点 6Å 邻域点数
    from scipy.spatial import cKDTree
    tree = cKDTree(sp)
    cnt = tree.query_ball_point(spw, r=6.0, return_length=True)
    feats = [float(np.mean(kd_v)), float(np.mean(ch_v)), float(np.mean(do_v)),
             float(np.mean(ac_v)), float(np.mean(cnt))]
    return dict(feats=feats, plddt_med=float(np.median(bf_v)), n_sp=int(win_mask.sum()))

def main():
    full = json.load(open(os.path.join(AUX, 'cogene_auxarf_full_output.json')))
    rows = [r for r in full['rows'] if 'apc_C40' in r and r.get('group') in ('YY', 'NN')]
    genes = sorted({r['arf'] for r in rows} | {r['iaa'] for r in rows})
    fdir = os.path.join(AUX, 'af_models')
    geo = {}
    for g in genes:
        p = os.path.join(fdir, f'AF-{g}.pdb')
        if not os.path.exists(p) or os.path.getsize(p) < 50000:
            continue
        try:
            r = window_feats(p)
            if r:
                geo[g] = r
        except Exception as e:
            print(f'{g} 几何提取失败: {e}')
    print(f'几何通道覆盖: {len(geo)}/{len(genes)}', flush=True)

    F = np.array([geo[g]['feats'] for g in geo])
    mu, sd = F.mean(0), F.std(0) + 1e-9
    zs = {g: ((np.array(geo[g]['feats']) - mu) / sd) for g in geo}

    data = []
    for r in rows:
        a, b = r['arf'], r['iaa']
        if a not in geo or b not in geo:
            continue
        g3 = float(np.linalg.norm(zs[a] - zs[b]))
        g1 = abs(geo[a]['feats'][0] - geo[b]['feats'][0])
        g2 = abs(geo[a]['feats'][1] - geo[b]['feats'][1])
        data.append(dict(arf=a, iaa=b, y=1 if r['group'] == 'YY' else 0,
                         coev=r['apc_C40'], g1=g1, g2=g2, g3=g3))
    y = np.array([d['y'] for d in data])
    coev = np.array([d['coev'] for d in data])
    G = {k: np.array([d[k] for d in data]) for k in ('g1', 'g2', 'g3')}
    plddt = [np.median([geo[d['arf']]['plddt_med'], geo[d['iaa']]['plddt_med']]) for d in data]
    print(f'评估集: n={len(data)} (YY={y.sum()} NN={(1-y).sum()})', flush=True)

    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.metrics import roc_auc_score, average_precision_score

    def cv_auc(X):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
        ps = np.zeros_like(y, dtype=float)
        for tr, te in skf.split(X, y):
            m = LogisticRegression(C=1.0, max_iter=1000).fit(X[tr], y[tr])
            ps[te] = m.predict_proba(X[te])[:, 1]
        return float(roc_auc_score(y, ps)), float(average_precision_score(y, ps)), ps

    def z(v): return ((v - v.mean()) / (v.std() + 1e-9)).reshape(-1, 1)

    out = dict(evaluation_set=dict(n=len(data), yy=int(y.sum()), nn=int((1 - y).sum())),
               plddt_window_median=float(np.median(plddt)),
               geo_coverage=f'{len(geo)}/{len(genes)}')
    for name, X in [('coev_only', z(coev)), ('geo_G1', z(G['g1'])),
                    ('geo_G2', z(G['g2'])), ('geo_G3', z(G['g3'])),
                    ('hybrid', np.hstack([z(coev), z(G['g3'])]))]:
        auc, ap, ps = cv_auc(X)
        out[name] = dict(auroc=round(auc, 4), auprc=round(ap, 4))
        print(f'{name}: AUROC={auc:.4f} AUPRC={ap:.4f}', flush=True)

    mc = max(out['coev_only']['auroc'], out['geo_G3']['auroc'])
    out['verdict'] = dict(
        J1_hybrid_gain=bool(out['hybrid']['auroc'] > mc + 0.05),
        J2_geo_signal=('signal' if abs(out['geo_G3']['auroc'] - 0.5) >= 0.05
                       else ('weak' if abs(out['geo_G3']['auroc'] - 0.5) >= 0.02 else 'none')),
        J3_boundary=bool(out['hybrid']['auroc'] <= mc))
    print('判定:', json.dumps(out['verdict'], ensure_ascii=False), flush=True)
    json.dump(out, open(os.path.join(AUX, 'b4_hybrid_output.json'), 'w'), ensure_ascii=False, indent=1)
    print('OK b4_hybrid_output.json', flush=True)

if __name__ == '__main__':
    main()
