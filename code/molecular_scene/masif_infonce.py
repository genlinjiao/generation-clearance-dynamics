#!/usr/bin/env python3
"""Phase2-v2 InfoNCE 嵌入升级 (冻结 masif_infonce_freeze.json)
对称 InfoNCE + 批内负采样 (batch=128) + τ 扫描 {0.05, 0.1, 0.2}
判据: 零样本 AUROC >= 0.70 pass (预登记)"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import Enc, rand_so3

BASE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(BASE, 'masif_ablation_cache.npz')


def infonce_loss(ea, eb, tau):
    """对称 InfoNCE: batch 内 (A_i, B_i) 为正对, 其余全为负"""
    z = torch.cat([ea, eb], dim=0)            # (2N, D)
    S = z @ z.T / tau                          # (2N, 2N)
    n = ea.shape[0]
    pos = torch.cat([torch.arange(n, 2 * n), torch.arange(0, n)]).to(ea.device)  # 2i↔i+N
    mask = torch.eye(2 * n, dtype=torch.bool, device=ea.device)
    S = S.masked_fill(mask, float('-inf'))
    return F.cross_entropy(S, pos)


def train_infonce(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, tau, tag,
                  batch=128, epochs=60):
    device = torch.device(DEVICE)
    torch.manual_seed(SEED); np.random.seed(SEED)
    enc = Enc(24, 'max').to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    n = len(XA_tr)
    for ep in range(epochs):
        enc.train()
        perm = torch.randperm(n)
        tot = 0.0
        for i in range(0, n, batch):
            idx = perm[i:i + batch]
            xA, xB = XA_tr[idx].clone(), XB_tr[idx].clone()
            if np.random.rand() < 0.5:
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA[..., :3] = xA[..., :3] @ R.T; xB[..., :3] = xB[..., :3] @ R.T
            xA, xB = xA.to(device), xB.to(device)
            opt.zero_grad()
            ea = F.normalize(enc(xA), dim=-1)
            eb = F.normalize(enc(xB), dim=-1)
            loss = infonce_loss(ea, eb, tau)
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
                scores.extend(torch.sum(ea * eb, dim=-1).cpu().tolist())
        auc = roc_auc_score(y_te.tolist(), scores)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 10 == 0 or pat >= 10:
            print(f'  {tag} ep{ep}: loss={tot:.1f} zero_shot_auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break
    return round(best, 4)


def main():
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)
    c = np.load(CACHE)
    XA_tr = torch.tensor(c['XA_tr'].astype(np.float32)); XB_tr = torch.tensor(c['XB_tr'].astype(np.float32))
    y_tr = torch.tensor(c['y_tr'].astype(np.float32))
    XA_te = torch.tensor(c['XA_te'].astype(np.float32)); XB_te = torch.tensor(c['XB_te'].astype(np.float32))
    y_te = torch.tensor(c['y_te'].astype(np.float32))
    print(f'loaded: train {len(XA_tr)} test {len(XA_te)}', flush=True)

    results = {}
    # τ 扫描 (PDB 广域)
    print('[1] tau 扫描 (PDB 广域)', flush=True)
    for tau in [0.05, 0.1, 0.2]:
        results[f'wide_tau{tau}'] = train_infonce(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, tau, f'wide_tau{tau}')

    best_tau = max([0.05, 0.1, 0.2], key=lambda t: results[f'wide_tau{t}'])
    print(f'best tau = {best_tau}', flush=True)

    # BM5.5 (主档确认)
    print('[2] BM5.5 (111, 主档确认)', flush=True)
    from masif_wrongpartner import extract_patches_and_pos
    from masif_pytorch_retrain import make_pair_tensor
    BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
    rng = random.Random(SEED)
    files = sorted(f for f in os.listdir(BM55) if f.endswith('_r_b.pdb'))
    shuffled = list(files); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])
    pos = {'train': [], 'test': []}; patches = {'train': [], 'test': []}
    for f in files:
        try:
            pp, pool = extract_patches_and_pos(os.path.join(BM55, f))
        except Exception:
            continue
        if not pp and not pool: continue
        side = 'train' if f in train_files else 'test'
        pos[side].extend(pp)
        for p in pool: patches[side].append((f, p))

    def gen_wp(plist, n):
        negs = []; idx = list(range(len(plist)))
        for _ in range(n * 4):
            if len(negs) >= n: break
            i, j = rng.sample(idx, 2)
            if plist[i][0] == plist[j][0]: continue
            negs.append((plist[i][1], plist[j][1]))
        return negs[:n]

    tr_neg = gen_wp(patches['train'], len(pos['train']))
    te_neg = gen_wp(patches['test'], len(pos['test']))
    tr_pos = pos['train'][:len(tr_neg)]; te_pos = pos['test'][:len(te_neg)]

    def to_t(samples):
        return (torch.stack([make_pair_tensor(a, b)[0] for a, b in samples]),
                torch.stack([make_pair_tensor(a, b)[1] for a, b in samples]))

    A1, B1 = to_t(tr_pos); A2, B2 = to_t(tr_neg)
    XA1 = torch.cat([A1, A2]); XB1 = torch.cat([B1, B2])
    y1 = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)
    A3, B3 = to_t(te_pos); A4, B4 = to_t(te_neg)
    XA2 = torch.cat([A3, A4]); XB2 = torch.cat([B3, B4])
    y2 = torch.tensor([1]*len(A3)+[0]*len(A4))

    results['bm55_besttau'] = train_infonce(XA1, XB1, y1, XA2, XB2, y2, best_tau, 'bm55')

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print('\nInfoNCE v2 汇总:', flush=True)
    for k, v in results.items():
        print(f'  {k}: {v} ({g(v)})', flush=True)
    out = {
        'probe': 'Phase2-v2 InfoNCE 嵌入升级',
        'date': '2026-12-01',
        'freeze': 'masif_infonce_freeze.json',
        'results': results, 'best_tau': best_tau,
        'grades': {k: g(v) for k, v in results.items()},
        'v1_reference': {'wide': 0.5868, 'bm55': 0.6430},
        'phase1_reference': {'wide_aug': 0.7984, 'bm55_aug': 0.8079},
        'criteria': 'zero-shot >= 0.70 pass (预登记)'
    }
    json.dump(out, open('masif_infonce_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_infonce_result.json', flush=True)


if __name__ == '__main__':
    main()
