#!/usr/bin/env python3
"""Phase2-v4 同结构难负嵌入通道 (冻结 masif_v4_freeze.json)
主臂: pairwise contrastive + 同结构负  |  对照臂: InfoNCE + 同结构负
判据: 零样本 AUROC(pos vs neg_same) >= 0.70 pass; gate3 基线 0.4255"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import Enc, rand_so3
from masif_infonce import infonce_loss
from masif_v3_gate3 import extract_three_class

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')


def contrastive_loss(ea, eb, y, margin=1.0):
    d = 1.0 - torch.sum(ea * eb, dim=-1)
    pos = d ** 2
    neg = torch.clamp(margin - d, min=0) ** 2
    return torch.mean(y * pos + (1 - y) * neg)


def train(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, tag, loss_kind='contrastive', epochs=60):
    device = torch.device(DEVICE)
    torch.manual_seed(SEED); np.random.seed(SEED)
    enc = Enc(27, 'max').to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    n = len(XA_tr)
    for ep in range(epochs):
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
            ea = F.normalize(enc(xA), dim=-1)
            eb = F.normalize(enc(xB), dim=-1)
            loss = contrastive_loss(ea, eb, lb) if loss_kind == 'contrastive' \
                else infonce_loss(ea, eb, 0.1)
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
        auc = roc_auc_score(y_te, scores)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 10 == 0 or pat >= 10:
            print(f'  {tag} ep{ep}: loss={tot:.2f} auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break
    print(f'  {tag}: best={best:.4f}', flush=True)
    return round(best, 4)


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
    n_ok = 0
    for f in files:
        cid = f.split('_r_b')[0]
        try:
            p, nc, ns = extract_three_class(os.path.join(BM55, f))
        except Exception:
            continue
        if not p or not ns:
            continue
        n_ok += 1
        if cid in train_files:
            tr_pos.extend(p[:25]); tr_neg.extend(ns[:15])
        else:
            te_pos.extend(p[:25]); te_neg.extend(ns[:15])
    print(f'ok={n_ok} train {len(tr_pos)}+/{len(tr_neg)}- test {len(te_pos)}+/{len(te_neg)}-', flush=True)

    rng.shuffle(tr_pos); rng.shuffle(tr_neg)
    n_tr = min(len(tr_pos), len(tr_neg), 8000)
    tr_pos, tr_neg = tr_pos[:n_tr], tr_neg[:n_tr]
    n_te = min(len(te_pos), len(te_neg))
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

    print('[1] 主臂: pairwise contrastive + 同结构难负', flush=True)
    r_con = train(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, 'contrastive', 'contrastive')
    print('[2] 对照臂: InfoNCE + 同结构难负', flush=True)
    r_info = train(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, 'infonce', 'infonce')

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\nv4 汇总 (gate3 基线 0.4255):', flush=True)
    print(f'  contrastive: {r_con} ({g(r_con)})', flush=True)
    print(f'  infonce:     {r_info} ({g(r_info)})', flush=True)
    out = {
        'probe': 'Phase2-v4 同结构难负嵌入通道',
        'date': '2026-12-01',
        'freeze': 'masif_v4_freeze.json',
        'n_complexes': n_ok, 'n_train': len(XA_tr), 'n_test': len(XA_te),
        'results': {'contrastive_same_neg': r_con, 'infonce_same_neg': r_info},
        'grades': {'contrastive_same_neg': g(r_con), 'infonce_same_neg': g(r_info)},
        'gate3_baseline': 0.4255,
        'criteria': '>=0.70 pass (接触态几何判别, 非完整互补性——诚实边界见冻结)',
        'note': '训练负=评估负=同结构非接触对, 结构身份通道关闭'
    }
    json.dump(out, open('masif_v4_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_v4_result.json', flush=True)


if __name__ == '__main__':
    main()
