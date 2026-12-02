#!/usr/bin/env python3
"""三关第三关: E3 高分是互补性还是结构身份?
对照负设计: neg_cross=跨结构界面对(错误伙伴) vs neg_same=同结构非接触对
若 neg_same 分数接近正对 -> encoder 塌缩到结构聚类(记身份非互补) -> 0.98 作废
若 neg_same 与 neg_cross 同低 -> 真互补性学习"""
import json, os, random
import numpy as np
import torch
import torch.nn.functional as F
from collections import defaultdict
from scipy.spatial import cKDTree

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import rand_so3
from masif_encoder_v3 import parse_residues_v3, Enc
from masif_infonce import infonce_loss

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
AA_IDX = {'A':0,'C':1,'D':2,'E':3,'F':4,'G':5,'H':6,'I':7,'K':8,'L':9,'M':10,
          'N':11,'P':12,'Q':13,'R':14,'S':15,'T':16,'V':17,'W':18,'Y':19}


def extract_three_class(path, patch_radius=12.0, max_patch=20):
    """返回 (pos对, neg_cross对, neg_same对)——neg_same = 同复合物两链 >20Å 补丁对"""
    res = parse_residues_v3(path)
    chains = defaultdict(list)
    for (chain, resseq), info in res.items():
        chains[chain].append((chain, resseq, info))
    if len(chains) < 2:
        return [], [], []
    chain_ids = sorted(chains.keys())
    pos, ncross, nsame = [], [], []
    seen = set()

    for i, ca in enumerate(chain_ids):
        for cb in chain_ids[i+1:]:
            ra, rb = chains[ca], chains[cb]
            if len(ra) < 5 or len(rb) < 5:
                continue
            ca_ = np.array([x[2]['centroid'] for x in ra])
            cb_ = np.array([x[2]['centroid'] for x in rb])
            ta = cKDTree(ca_)
            d, _ = ta.query(cb_, k=1)
            contact = np.where(d <= 8.0)[0]
            far = np.where(d > 20.0)[0]
            if len(contact) == 0:
                continue
            tree_a, tree_b = cKDTree(ca_), cKDTree(cb_)

            def patch(rl, tree, cent, ci):
                c0 = cent[ci]
                idx = tree.query_ball_point(c0, patch_radius)[:20]
                pts = []
                for j in idx:
                    f = rl[j][2]
                    rel = f['centroid'] - c0
                    oh = [0.0]*20
                    if f['aa1'] in AA_IDX: oh[AA_IDX[f['aa1']]] = 1.0
                    pts.append(list(rel) + oh + [min(1.0, f['n_atoms']/20.0),
                                                min(1.0, f['gyr']/10.0), f['hydro'], f['hetero']])
                while len(pts) < 20: pts.append(pts[-1])
                return pts[:20]

            for bi in contact[:25]:
                dd, ai = ta.query(cb_[bi].reshape(1,-1), k=1)
                pa = patch(ra, tree_a, ca_, ai[0]); pb = patch(rb, tree_b, cb_, bi)
                if len(pos) < 40: pos.append((pa, pb))
                ka, kb = (ca, ai[0]), (cb, bi)
                if ka not in seen: seen.add(ka); ncross.append((pa, None))
                if kb not in seen: seen.add(kb); ncross.append((pb, None))
            for bi in far[:10]:
                dd, ai = ta.query(cb_[bi].reshape(1,-1), k=1)
                if len(nsame) < 60:
                    pa = patch(ra, tree_a, ca_, ai[0]); pb = patch(rb, tree_b, cb_, bi)
                    nsame.append((pa, pb))
    return pos, ncross, nsame


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    files = sorted(f for f in os.listdir(BM55) if f.endswith('_r_b.pdb'))
    cids = [f.split('_r_b')[0] for f in files]
    shuffled = list(cids); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    # 提取三类对
    pos_tr, pool_tr = [], []
    pos_te, cross_te, same_te = [], [], []
    cross_pool = []
    for f in files:
        cid = f.split('_r_b')[0]
        try:
            p, nc, ns = extract_three_class(os.path.join(BM55, f))
        except Exception:
            continue
        if not p and not nc:
            continue
        if cid in train_files:
            pos_tr.extend(p)
            for x in nc:
                if x[1] is None: pool_tr.append((cid, x[0]))
        else:
            pos_te.extend(p[:25])
            for x in nc:
                cross_pool.append((cid, x[0]))
            same_te.extend(ns[:15])

    print(f'train pos={len(pos_tr)} pool={len(pool_tr)} | test pos={len(pos_te)} cross={len(cross_te)} same={len(same_te)}', flush=True)

    # 训练正对 + 跨结构负 (同 v2/v3 配置)
    idx_c = list(range(len(cross_pool)))
    for _ in range(len(pos_te) * 2):
        if len(cross_te) >= len(pos_te): break
        i, j = rng.sample(idx_c, 2)
        if cross_pool[i][0] == cross_pool[j][0]: continue
        cross_te.append((cross_pool[i][1], cross_pool[j][1]))
    cross_te = cross_te[:len(pos_te)]

    tr_neg = []
    idx = list(range(len(pool_tr)))
    for _ in range(len(pos_tr) * 4):
        if len(tr_neg) >= len(pos_tr): break
        i, j = rng.sample(idx, 2)
        if pool_tr[i][0] == pool_tr[j][0]: continue
        tr_neg.append((pool_tr[i][1], pool_tr[j][1]))
    tr_neg = tr_neg[:len(pos_tr)]
    pos_tr = pos_tr[:len(tr_neg)]

    def to_t(samples):
        A = torch.tensor(np.stack([np.array(a, dtype=np.float32) for a, b in samples]))
        B = torch.tensor(np.stack([np.array(b, dtype=np.float32) for a, b in samples]))
        return A, B

    A1, B1 = to_t(pos_tr); A2, B2 = to_t(tr_neg)
    XA_tr = torch.cat([A1, A2]); XB_tr = torch.cat([B1, B2])
    y_tr = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)

    torch.manual_seed(SEED); np.random.seed(SEED)
    enc = Enc(27, width=128).to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    n = len(XA_tr)
    for ep in range(60):
        enc.train()
        perm = torch.randperm(n)
        for i in range(0, n, 128):
            idx = perm[i:i+128]
            xA, xB = XA_tr[idx].clone(), XB_tr[idx].clone()
            if np.random.rand() < 0.5:
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA[..., :3] = xA[..., :3] @ R.T; xB[..., :3] = xB[..., :3] @ R.T
            xA, xB = xA.to(device), xB.to(device)
            opt.zero_grad()
            loss = infonce_loss(F.normalize(enc(xA), dim=-1), F.normalize(enc(xB), dim=-1), 0.1)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(enc.parameters(), 1.0)
            opt.step()
        if ep % 10 == 0:
            print(f'  train ep{ep}', flush=True)

    enc.eval()
    def dots(samples):
        A, B = to_t(samples)
        out = []
        with torch.no_grad():
            for i in range(0, len(A), 256):
                ea = F.normalize(enc(A[i:i+256].to(device)), dim=-1)
                eb = F.normalize(enc(B[i:i+256].to(device)), dim=-1)
                out.extend(torch.sum(ea*eb, dim=-1).cpu().tolist())
        return np.array(out)

    d_pos = dots(pos_te); d_cross = dots(cross_te); d_same = dots(same_te)
    print(f'\n== 三类 dot 分布 ==', flush=True)
    print(f'  正对(同结构接触)      mean={d_pos.mean():.4f} median={np.median(d_pos):.4f}', flush=True)
    print(f'  neg_cross(跨结构界面) mean={d_cross.mean():.4f} median={np.median(d_cross):.4f}', flush=True)
    print(f'  neg_same(同结构非接触) mean={d_same.mean():.4f} median={np.median(d_same):.4f}', flush=True)

    from sklearn.metrics import roc_auc_score
    y1 = np.r_[np.ones(len(d_pos)), np.zeros(len(d_cross))]
    y2 = np.r_[np.ones(len(d_pos)), np.zeros(len(d_same))]
    auc_cross = roc_auc_score(y1, np.r_[d_pos, d_cross])
    auc_same = roc_auc_score(y2, np.r_[d_pos, d_same])
    print(f'\n  AUROC(pos vs neg_cross) = {auc_cross:.4f}', flush=True)
    print(f'  AUROC(pos vs neg_same)  = {auc_same:.4f}', flush=True)

    verdict_same = 'STRUCTURE_IDENTITY_COLLAPSE' if auc_same < 0.6 else 'TRUE_COMPLEMENTARITY'
    print(f'\n裁决: {verdict_same}', flush=True)
    out = {
        'probe': '三关第三关: E3 结构身份 vs 真互补性',
        'date': '2026-12-01',
        'dots': {'pos': float(d_pos.mean()), 'neg_cross': float(d_cross.mean()), 'neg_same': float(d_same.mean())},
        'auroc': {'pos_vs_neg_cross': round(float(auc_cross), 4), 'pos_vs_neg_same': round(float(auc_same), 4)},
        'verdict': verdict_same,
        'interpretation': ('E3 0.98 作废: encoder 塌缩到结构身份聚类, neg_same 与正对不可分——错误伙伴负+InfoNCE 批内负采样下最优解是记结构非学互补'
                           if auc_same < 0.6 else
                           'E3 高分含真互补性成分: 同结构非接触对也被正确推远')
    }
    json.dump(out, open('masif_v3_gate3_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_v3_gate3_result.json', flush=True)


if __name__ == '__main__':
    main()
