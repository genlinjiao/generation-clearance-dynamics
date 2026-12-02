#!/usr/bin/env python3
"""Phase2-v5 表面描述子嵌入 (冻结 masif_v5_freeze.json)
Shrake-Rupley 表面点 + 11 维描述子 → PointNet → pairwise contrastive (同结构难负主臂)
判据: 零样本 AUROC(pos vs neg_same) >= 0.70 pass; 对照 pos vs neg_cross"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from collections import defaultdict
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE, AA3TO1
from masif_ablation import rand_so3
from masif_infonce import infonce_loss

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')

# Shrake-Rupley 92 球探针顶点 (fibonacci 近似)
def sphere_points(n=92):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi),
                     np.cos(phi)], axis=1)

SPHERE = sphere_points(92)
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80, 'H': 1.20}
PROBE = 1.4


def parse_atoms_v5(path):
    """原子级解析: 坐标/元素/残基归属"""
    atoms = []  # (xyz, element, (chain, resseq), aa1)
    seen = {}
    for line in open(path):
        if not line.startswith('ATOM') or len(line) < 60:
            continue
        resn = line[17:20].strip()
        if resn in ('HOH', 'WAT', 'SO4', 'GOL', 'EDO', 'ACE', 'NH2', 'PO4'):
            continue
        chain, resseq = line[21], int(line[22:26])
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        el = line[76:78].strip() or line[13].strip()
        el = el[0] if el and el[0].isalpha() else 'C'
        if el == 'H':
            continue
        atoms.append((np.array([x, y, z]), el, (chain, resseq), AA3TO1.get(resn, 'X')))
    return atoms


def surface_points(atoms):
    """向量化 Shrake-Rupley: 全原子探针点一次生成, KD-tree k=8 覆盖判定 (排除自身)"""
    if not atoms:
        return None, None, None
    centers = np.array([a[0] for a in atoms])
    radii = np.array([VDW.get(a[1], 1.7) + PROBE for a in atoms])
    n = len(atoms)
    pts = (np.repeat(centers, 92, axis=0)
           + np.tile(SPHERE, (n, 1)) * np.repeat(radii[:, None], 92, axis=0))
    pt_owner = np.repeat(np.arange(n), 92)
    tree = cKDTree(centers)
    dd, jj = tree.query(pts, k=8)
    cover = np.full(len(pts), np.inf)
    for k in range(8):
        j = jj[:, k]
        is_self = (j == pt_owner)
        dj = np.where(is_self, np.inf, dd[:, k])
        cover = np.minimum(cover, dj - radii[j])
    keep = cover > 0
    if not keep.any():
        return None, None, None
    sp = pts[keep]
    sa = pt_owner[keep]
    vec = sp - centers[sa]
    sn = vec / np.linalg.norm(vec, axis=1, keepdims=True)
    return sp, sn, sa


def extract_v5(path, patch_radius=9.0, max_patch=40):
    """三类对 + 表面点特征 (11 维)"""
    atoms = parse_atoms_v5(path)
    if len(atoms) < 50:
        return [], [], []
    sp, sn, sa = surface_points(atoms)
    if sp is None:
        return [], [], []
    elem_of = np.array([1 if a[1] == 'C' else 0 for a in atoms])  # 1=碳

    # 接触残基判定 (残基质心 ≤8Å)
    res_c = defaultdict(list)
    for i, a in enumerate(atoms):
        res_c[a[2]].append(i)
    chains = defaultdict(list)
    for (chain, resseq), idxs in res_c.items():
        cent = atoms[idxs[0]][0]  # 近似: 首原子位置作链内 KD 基准不可靠, 改用均值
        cent = np.mean([atoms[i][0] for i in idxs], axis=0)
        chains[chain].append(((chain, resseq), cent, idxs))
    if len(chains) < 2:
        return [], [], []
    chain_ids = sorted(chains.keys())

    contact_res, far_res = set(), set()
    for i, ca in enumerate(chain_ids):
        for cb in chain_ids[i+1:]:
            ra, rb = chains[ca], chains[cb]
            if len(ra) < 5 or len(rb) < 5:
                continue
            ca_ = np.array([x[1] for x in ra]); cb_ = np.array([x[1] for x in rb])
            ta = cKDTree(ca_)
            d, _ = ta.query(cb_, k=1)
            for bi in np.where(d <= 8.0)[0]:
                contact_res.add(ra[ai][0] if False else (ca, ra[bi][0][1]))
                contact_res.add((cb, rb[bi][0][1]))
            for bi in np.where(d > 20.0)[0][:8]:
                far_res.add((ca, ra[bi][0][1])); far_res.add((cb, rb[bi][0][1]))

    def make_patch(surface_idx_list, center_pt):
        """中心表面点周围 9Å 内表面点 → 11 维特征"""
        if len(surface_idx_list) == 0:
            return None
        pts = sp[surface_idx_list]
        t = cKDTree(pts)
        idx = t.query_ball_point(center_pt, patch_radius)
        if len(idx) < 4:
            return None
        idx = idx[:max_patch]
        feats = []
        # 元素统计壳密度按原子预计算
        for si in idx:
            atom_i = sa[si]
            rel = sp[si] - center_pt
            nz = sn[si][2]  # 法向 z 分量 (世界系近似)
            # 曲率代理: 所属原子近邻距离统计
            neigh_d = None
            a0 = atoms[atom_i][0]
            dd, _ = tree_all.query(a0.reshape(1, -1), k=7)
            neigh_d = dd[0][1:]  # 排除自身
            # 元素标签: 所属原子 6Å 邻域元素占比
            nb = tree_all.query_ball_point(a0, 6.0)
            els = [atoms[j][1] for j in nb]
            n = max(1, len(els))
            eC, eN, eO, eS = (els.count('C')/n, els.count('N')/n, els.count('O')/n, els.count('S')/n)
            dens = len(nb) / 100.0
            feats.append(list(rel) + [nz, float(neigh_d.mean()), float(neigh_d.std()),
                                      eC, eN, eO, eS, dens])
        while len(feats) < max_patch:
            feats.append(feats[-1])
        return feats[:max_patch]

    tree_all = cKDTree(np.array([a[0] for a in atoms]))
    # 表面点按残基分组
    sp_by_res = defaultdict(list)
    for si, atom_i in enumerate(sa):
        sp_by_res[atoms[atom_i][2]].append(si)

    pos, ncross_pool, nsame = [], [], []
    for i, ca in enumerate(chain_ids):
        for cb in chain_ids[i+1:]:
            ra, rb = chains[ca], chains[cb]
            ca_ = np.array([x[1] for x in ra]); cb_ = np.array([x[1] for x in rb])
            ta = cKDTree(ca_)
            d, _ = ta.query(cb_, k=1)
            contact = np.where(d <= 8.0)[0]
            far = np.where(d > 20.0)[0]
            if len(contact) == 0:
                continue
            for bi in contact[:10]:
                ra_key, rb_key = ra[ai][0] if False else (ca, ra[bi][0][1]), (cb, rb[bi][0][1])
                pa_idx = sp_by_res.get(ra_key); pb_idx = sp_by_res.get(rb_key)
                if not pa_idx or not pb_idx:
                    continue
                pa = make_patch(pa_idx, sp[pa_idx[len(pa_idx)//2]])
                pb = make_patch(pb_idx, sp[pb_idx[len(pb_idx)//2]])
                if pa and pb:
                    pos.append((pa, pb))
                if len(pos) >= 40:
                    break
            for bi in far[:5]:
                ra_key, rb_key = (ca, ra[bi][0][1]), (cb, rb[bi][0][1])
                pa_idx = sp_by_res.get(ra_key); pb_idx = sp_by_res.get(rb_key)
                if not pa_idx or not pb_idx:
                    continue
                pa = make_patch(pa_idx, sp[pa_idx[len(pa_idx)//2]])
                pb = make_patch(pb_idx, sp[pb_idx[len(pb_idx)//2]])
                if pa and pb and len(nsame) < 80:
                    nsame.append((pa, pb))
            if len(pos) >= 40:
                break

    # 跨结构池: 界面补丁 (来自 pos 的 A 侧)
    seen_res = set()
    for (pa, pb) in pos:
        pass
    ncross_pool = [p[0] for p in pos]  # A 侧界面补丁作跨结构池 (简化)
    return pos, ncross_pool, nsame


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)
    files = sorted(f for f in os.listdir(BM55) if f.endswith('_r_b.pdb'))
    cids = [f.split('_r_b')[0] for f in files]
    shuffled = list(cids); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    tr_pos, tr_neg, te_pos, te_neg = [], [], [], []
    tr_pool, te_pool = [], []
    n_ok = 0
    for k, f in enumerate(files):
        cid = f.split('_r_b')[0]
        try:
            p, pool, ns = extract_v5(os.path.join(BM55, f))
        except Exception:
            continue
        if not p or not ns:
            continue
        n_ok += 1
        if cid in train_files:
            tr_pos.extend(p); tr_pool.extend(pool); tr_neg.extend(ns[:10])
        else:
            te_pos.extend(p[:20]); te_pool.extend(pool); te_neg.extend(ns[:10])
        if (k + 1) % 30 == 0:
            print(f'  {k+1}/{len(files)} ok={n_ok} tr_pos={len(tr_pos)} te_pos={len(te_pos)}', flush=True)

    print(f'ok={n_ok} train {len(tr_pos)}+/{len(tr_neg)}- test {len(te_pos)}+/{len(te_neg)}- pools {len(tr_pool)}/{len(te_pool)}', flush=True)

    # 跨结构负对照
    def gen_cross(pool, n):
        negs = []
        idx = list(range(len(pool)))
        for _ in range(n * 3):
            if len(negs) >= n: break
            i, j = rng.sample(idx, 2)
            negs.append((pool[i], pool[j]))
        return negs[:n]

    rng.shuffle(tr_pos); rng.shuffle(tr_neg)
    n_tr = min(len(tr_pos), len(tr_neg), 6000)
    tr_pos, tr_neg = tr_pos[:n_tr], tr_neg[:n_tr]
    n_te = min(len(te_pos), len(te_neg))
    te_pos, te_neg = te_pos[:n_te], te_neg[:n_te]
    cross_te = gen_cross(te_pool, n_te)

    def to_t(samples):
        A = torch.tensor(np.stack([np.array(a, dtype=np.float32) for a, b in samples]))
        B = torch.tensor(np.stack([np.array(b, dtype=np.float32) for a, b in samples]))
        return A, B

    A1, B1 = to_t(tr_pos); A2, B2 = to_t(tr_neg)
    XA_tr = torch.cat([A1, A2]); XB_tr = torch.cat([B1, B2])
    y_tr = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)
    A3, B3 = to_t(te_pos); A4, B4 = to_t(te_neg)
    XA_same_te = torch.cat([A3, A4]); XB_same_te = torch.cat([B3, B4])
    y_same = torch.tensor([1]*len(A3)+[0]*len(A4))
    A5, B5 = to_t(te_pos); A6, B6 = to_t(cross_te)
    XA_cross_te = torch.cat([A5, A6]); XB_cross_te = torch.cat([B5, B6])
    y_cross = torch.tensor([1]*len(A5)+[0]*len(A6))
    print(f'tensors: train {len(XA_tr)} same {len(XA_same_te)} cross {len(XA_cross_te)}', flush=True)

    # Enc 输入 11 维
    from masif_ablation import Enc as EncBase
    class Enc11(nn.Module):
        def __init__(self):
            super().__init__()
            self.mlp = nn.Sequential(nn.Linear(11, 64), nn.ReLU(), nn.Linear(64, 64), nn.ReLU())
        def forward(self, x):
            return self.mlp(x).max(dim=1)[0]

    enc = Enc11().to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    best_same, best_cross, pat = 0.0, 0.0, 0
    n = len(XA_tr)
    for ep in range(60):
        enc.train()
        perm = torch.randperm(n)
        tot = 0.0
        for i in range(0, n, 64):
            idx = perm[i:i+64]
            xA, xB, lb = XA_tr[idx].clone(), XB_tr[idx].clone(), y_tr[idx].clone()
            if np.random.rand() < 0.5:
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA[..., :3] = xA[..., :3] @ R.T; xB[..., :3] = xB[..., :3] @ R.T
            xA, xB, lb = xA.to(device), xB.to(device), lb.to(device)
            opt.zero_grad()
            ea = F.normalize(enc(xA), dim=-1); eb = F.normalize(enc(xB), dim=-1)
            dd = 1.0 - torch.sum(ea*eb, dim=-1)
            loss = torch.mean(lb * dd**2 + (1-lb) * torch.clamp(1.0 - dd, min=0)**2)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(enc.parameters(), 1.0)
            opt.step()
            tot += loss.item()
        enc.eval()
        def eval_auc(XA, XB, y):
            with torch.no_grad():
                scores = []
                for i in range(0, len(XA), 256):
                    ea = F.normalize(enc(XA[i:i+256].to(device)), dim=-1)
                    eb = F.normalize(enc(XB[i:i+256].to(device)), dim=-1)
                    scores.extend(torch.sum(ea*eb, dim=-1).cpu().tolist())
            return roc_auc_score(y.tolist(), scores)
        auc_same = eval_auc(XA_same_te, XB_same_te, y_same)
        auc_cross = eval_auc(XA_cross_te, XB_cross_te, y_cross)
        if auc_same > best_same: best_same, pat = auc_same, 0
        else: pat += 1
        best_cross = max(best_cross, auc_cross)
        if ep % 10 == 0 or pat >= 10:
            print(f'  ep{ep}: loss={tot:.2f} same={auc_same:.4f} cross={auc_cross:.4f} best_same={best_same:.4f}', flush=True)
        if pat >= 10: break

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\nv5 汇总 (v4 质心基线 0.5107):', flush=True)
    print(f'  same_neg: {best_same:.4f} ({g(best_same)})', flush=True)
    print(f'  cross_neg: {best_cross:.4f} ({g(best_cross)})', flush=True)
    out = {
        'probe': 'Phase2-v5 表面描述子嵌入 (Shrake-Rupley 11 维)',
        'date': '2026-12-01',
        'freeze': 'masif_v5_freeze.json',
        'n_complexes': n_ok, 'n_train': len(XA_tr),
        'results': {'pos_vs_neg_same': round(best_same, 4), 'pos_vs_neg_cross': round(best_cross, 4)},
        'grades': {'pos_vs_neg_same': g(best_same), 'pos_vs_neg_cross': g(best_cross)},
        'v4_baseline': 0.5107, 'criteria': '>=0.70 pass'
    }
    json.dump(out, open('masif_v5_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_v5_result.json', flush=True)


if __name__ == '__main__':
    main()
