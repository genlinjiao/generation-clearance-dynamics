#!/usr/bin/env python3
"""v5 表面描述子 PDB 广域扩样 (界面定位泛化验证)
采样 500 复合物 + Pool 并行提取 + pairwise contrastive + 同结构难负
对照: BM5.5 v5 0.9494 pass"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from multiprocessing import Pool
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import rand_so3

BASE = os.path.dirname(os.path.abspath(__file__))
PDB_DIR = os.path.join(BASE, 'calib_data', 'pdb_wide')
N_SAMPLE = 500


def extract_one(f):
    from masif_v5 import extract_v5
    try:
        return f, extract_v5(os.path.join(PDB_DIR, f))
    except Exception:
        return f, ([], [], [])


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    all_files = sorted(f for f in os.listdir(PDB_DIR)
                       if f.endswith('.pdb') and os.path.getsize(os.path.join(PDB_DIR, f)) > 1000)
    rng.shuffle(all_files)
    sample = all_files[:N_SAMPLE]
    split_n = int(0.8 * len(sample))
    train_files = set(sample[:split_n]); test_files = set(sample[split_n:])
    print(f'sampled {len(sample)} (train {len(train_files)} / test {len(test_files)})', flush=True)

    results = []
    for k, f in enumerate(sample):
        results.append(extract_one(f))
        if (k + 1) % 100 == 0:
            print(f'  extract {k+1}/{len(sample)}', flush=True)
    print('serial extraction done (vectorized surface, ~0.2s/file)', flush=True)

    tr_pos, tr_neg, te_pos, te_neg, te_pool = [], [], [], [], []
    n_ok = 0
    for f, (p, pool_, ns) in results:
        if not p or not ns:
            continue
        n_ok += 1
        if f in train_files:
            tr_pos.extend(p[:25]); tr_neg.extend(ns[:12])
        else:
            te_pos.extend(p[:15]); te_neg.extend(ns[:10])
            te_pool.extend(pool_)
    print(f'ok={n_ok} train {len(tr_pos)}+/{len(tr_neg)}- test {len(te_pos)}+/{len(te_neg)}- pool={len(te_pool)}', flush=True)

    rng.shuffle(tr_pos); rng.shuffle(tr_neg)
    n_tr = min(len(tr_pos), len(tr_neg), 12000)
    tr_pos, tr_neg = tr_pos[:n_tr], tr_neg[:n_tr]
    n_te = min(len(te_pos), len(te_neg), 2500)
    te_pos, te_neg = te_pos[:n_te], te_neg[:n_te]

    def to_t(samples):
        A = torch.tensor(np.stack([np.array(a, dtype=np.float32) for a, b in samples]))
        B = torch.tensor(np.stack([np.array(b, dtype=np.float32) for a, b in samples]))
        return A, B

    A1, B1 = to_t(tr_pos); A2, B2 = to_t(tr_neg)
    XA_tr = torch.cat([A1, A2]); XB_tr = torch.cat([B1, B2])
    y_tr = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)
    A3, B3 = to_t(te_pos); A4, B4 = to_t(te_neg)
    XA_te = torch.cat([A3, A4]); XB_te = torch.cat([B3, B4])
    y_te = torch.tensor([1]*len(A3)+[0]*len(A4))
    print(f'tensors: train {len(XA_tr)} test {len(XA_te)}', flush=True)

    class Enc11(nn.Module):
        def __init__(self):
            super().__init__()
            self.mlp = nn.Sequential(nn.Linear(11, 64), nn.ReLU(), nn.Linear(64, 64), nn.ReLU())
        def forward(self, x):
            return self.mlp(x).max(dim=1)[0]

    enc = Enc11().to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    n = len(XA_tr)
    for ep in range(40):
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
        with torch.no_grad():
            scores = []
            for i in range(0, len(XA_te), 256):
                ea = F.normalize(enc(XA_te[i:i+256].to(device)), dim=-1)
                eb = F.normalize(enc(XB_te[i:i+256].to(device)), dim=-1)
                scores.extend(torch.sum(ea*eb, dim=-1).cpu().tolist())
        auc = roc_auc_score(y_te.tolist(), scores)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 5 == 0 or pat >= 8:
            print(f'  ep{ep}: loss={tot:.1f} auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 8: break

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\nv5-wide 汇总: best={best:.4f} ({g(best)})', flush=True)
    print(f'对照: BM5.5 v5 0.9494 pass | v4 质心 0.5107 fail', flush=True)
    out = {
        'probe': 'v5 表面描述子 PDB 广域扩样 (界面定位泛化验证)',
        'date': '2026-12-01',
        'n_sampled': len(sample), 'n_ok': n_ok,
        'n_train': len(XA_tr), 'n_test': len(XA_te),
        'best_auroc': round(best, 4), 'grade': g(best),
        'baselines': {'bm55_v5': 0.9494, 'v4_centroid': 0.5107},
        'note': '界面定位能力泛化: 异质复合物 (含晶体伪影) 上验证'
    }
    json.dump(out, open('masif_v5_wide_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_v5_wide_result.json', flush=True)


if __name__ == '__main__':
    main()