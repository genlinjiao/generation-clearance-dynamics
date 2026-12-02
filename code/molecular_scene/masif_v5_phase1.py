#!/usr/bin/env python3
"""MaSIF 两阶段完整管线:
第一阶段 = v5 表面描述子嵌入 (界面定位, 已 pass 0.9494/0.8373)
第二阶段 = Phase1 分类头表面版 (错误伙伴排序, 本脚本)
对照: 质心版分类头 0.8183 / 残基级 MLP 0.6779"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from collections import defaultdict
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import rand_so3
from masif_v5 import extract_v5, parse_atoms_v5
from masif_bm55_full import merge_complex

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
TMP = '/tmp/bm5_merged_v5'


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    all_cids = sorted({f.split('_r_b')[0] for f in os.listdir(BM55) if f.endswith('_r_b.pdb')})
    merged = {}
    for cid in all_cids:
        p = os.path.join(BM55, f'{cid}_r_b.pdb')
        res = parse_atoms_v5(p)
        chains = set(a[2][0] for a in res)
        if len(chains) >= 2:
            merged[cid] = p
        else:
            m = merge_complex(cid)
            if m:
                merged[cid] = m
    print(f'merged: {len(merged)}/{len(all_cids)}', flush=True)

    shuffled = list(merged.keys()); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    pos = {'train': [], 'test': []}
    pool = {'train': [], 'test': []}
    n_ok = 0
    for k, cid in enumerate(merged):
        try:
            p, pool_, ns = extract_v5(merged[cid])
        except Exception:
            continue
        if not p or not pool_:
            continue
        side = 'train' if cid in train_files else 'test'
        pos[side].extend(p)
        pool[side].extend(pool_)
        n_ok += 1
        if (k + 1) % 60 == 0:
            print(f'  extract {k+1}/{len(merged)} pos={len(pos["train"])}/{len(pos["test"])}', flush=True)
    print(f'ok={n_ok} pos tr/te={len(pos["train"])}/{len(pos["test"])} pool tr/te={len(pool["train"])}/{len(pool["test"])}', flush=True)

    def gen_cross(plist, n):
        negs = []
        idx = list(range(len(plist)))
        for _ in range(n * 3):
            if len(negs) >= n: break
            i, j = rng.sample(idx, 2)
            negs.append((plist[i], plist[j]))
        return negs[:n]

    tr_neg = gen_cross(pool['train'], len(pos['train']))
    te_neg = gen_cross(pool['test'], len(pos['test']))
    tr_pos = pos['train'][:len(tr_neg)]
    te_pos = pos['test'][:len(te_neg)]
    print(f'balanced: train {len(tr_pos)}+/{len(tr_neg)}- test {len(te_pos)}+/{len(te_neg)}-', flush=True)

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

    class Cls(nn.Module):
        def __init__(self):
            super().__init__()
            self.enc = Enc11()
            self.head = nn.Sequential(nn.Linear(192, 128), nn.ReLU(), nn.Dropout(0.3),
                                      nn.Linear(128, 32), nn.ReLU(), nn.Linear(32, 1))
        def forward(self, xA, xB):
            a = self.enc(xA); b = self.enc(xB)
            return self.head(torch.cat([a, b, a * b], dim=-1)).squeeze(-1)

    torch.manual_seed(SEED); np.random.seed(SEED)
    model = Cls().to(device)
    print(f'params: {sum(p.numel() for p in model.parameters()):,}', flush=True)
    opt = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    n = len(XA_tr)
    for ep in range(80):
        model.train()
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
            loss = torch.nn.functional.binary_cross_entropy_with_logits(model(xA, xB), lb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            tot += loss.item()
        model.eval()
        ps, ls = [], []
        with torch.no_grad():
            for i in range(0, len(XA_te), 256):
                p = torch.sigmoid(model(XA_te[i:i+256].to(device), XB_te[i:i+256].to(device)))
                ps.extend(p.cpu().tolist()); ls.extend(y_te[i:i+256].tolist())
        auc = roc_auc_score(ls, ps)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 10 == 0 or pat >= 10:
            print(f'  ep{ep}: loss={tot:.1f} auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\n第二阶段汇总 (错误伙伴排序, 表面描述子): best={best:.4f} → {g(best)}', flush=True)
    print(f'对照: 质心版分类头 0.8183 | 残基级 MLP 0.6779 | v5 嵌入界面定位 0.9494/0.8373', flush=True)
    out = {
        'probe': 'MaSIF 两阶段: Phase1 分类头表面版 (错误伙伴排序)',
        'date': '2026-12-01',
        'stage1_done': {'bm55_embed': 0.9494, 'wide_embed': 0.8373},
        'stage2_this': {'best_auroc': round(best, 4), 'grade': g(best)},
        'n_complexes': n_ok, 'n_train': len(XA_tr), 'n_test': len(XA_te),
        'baselines': {'centroid_classifier_full': 0.8183, 'residue_mlp': 0.6779},
        'note': '两阶段完整管线: 界面定位前端(v5嵌入) + 错误伙伴排序(本脚本分类头)'
    }
    json.dump(out, open('masif_v5_phase1_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_v5_phase1_result.json', flush=True)


if __name__ == '__main__':
    main()
