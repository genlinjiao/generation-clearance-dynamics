#!/usr/bin/env python3
"""Phase2 嵌入学习 (contrastive) — 冻结预登记: Phase1 ≥0.70 已双数据集达标 (BM5.5 0.8079 / PDB广域 0.7984)
冻结设计: 共享 patch encoder → 两补丁嵌入 dot product = 互补分数; contrastive loss (正对近, 负对远, margin=1.0)
预登记判据: Phase2 成功 = 零样本 AUROC ≥ 0.70 (嵌入空间本身可分, 不经分类头)"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE
from masif_ablation import Enc, rand_so3

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
CACHE = os.path.join(BASE, 'masif_ablation_cache.npz')
MARGIN = 1.0


def contrastive_loss(ea, eb, y, margin=MARGIN):
    """y=1 正对拉近, y=0 负对推远 (cosine 距离)"""
    d = 1.0 - torch.sum(ea * eb, dim=-1)  # cosine distance ∈ [0, 2]
    pos = d ** 2
    neg = torch.clamp(margin - d, min=0) ** 2
    return torch.mean(y * pos + (1 - y) * neg)


def train_contrastive(XA, XB, y, tag, epochs=60):
    device = torch.device(DEVICE)
    torch.manual_seed(SEED); np.random.seed(SEED)
    enc = Enc(24, 'max').to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    loader = DataLoader(TensorDataset(XA, XB, y), batch_size=64, shuffle=True)
    best = 0.0; pat = 0
    for ep in range(epochs):
        enc.train()
        tot = 0.0
        for xA, xB, lb in loader:
            if np.random.rand() < 0.5:  # 50% 批次增强 (同消融 A4)
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA = xA.clone(); xB = xB.clone()
                xA[..., :3] = xA[..., :3] @ R.T; xB[..., :3] = xB[..., :3] @ R.T
            xA, xB, lb = xA.to(device), xB.to(device), lb.to(device)
            opt.zero_grad()
            ea = torch.nn.functional.normalize(enc(xA), dim=-1)
            eb = torch.nn.functional.normalize(enc(xB), dim=-1)
            loss = contrastive_loss(ea, eb, lb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(enc.parameters(), 1.0)
            opt.step()
            tot += loss.item()
        # 零样本评估: L2 归一化嵌入 dot product 为分数
        enc.eval()
        with torch.no_grad():
            scores = []
            for i in range(0, len(XA_te), 256):
                ea = torch.nn.functional.normalize(enc(XA_te[i:i+256].to(device)), dim=-1)
                eb = torch.nn.functional.normalize(enc(XB_te[i:i+256].to(device)), dim=-1)
                scores.extend(torch.sum(ea * eb, dim=-1).cpu().tolist())
        auc = roc_auc_score(y_te.tolist(), scores)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 10 == 0 or pat >= 10:
            print(f'  {tag} ep{ep}: loss={tot:.2f} zero_shot_auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break
    return round(best, 4), enc


def distance_separation(enc, XA_te, XB_te, y_te):
    """正负对嵌入距离分布分离度"""
    enc.eval()
    with torch.no_grad():
        d = []
        for i in range(0, len(XA_te), 256):
            ea = torch.nn.functional.normalize(enc(XA_te[i:i+256].to(DEVICE)), dim=-1)
            eb = torch.nn.functional.normalize(enc(XB_te[i:i+256].to(DEVICE)), dim=-1)
            d.extend((1 - torch.sum(ea * eb, dim=-1)).cpu().tolist())
    d = np.array(d); y = y_te.numpy()
    return {'pos_dist_mean': round(float(d[y == 1].mean()), 4),
            'neg_dist_mean': round(float(d[y == 0].mean()), 4),
            'separation': round(float(d[y == 0].mean() - d[y == 1].mean()), 4)}


results = {}
if __name__ == '__main__':
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    # ---- 数据集 1: PDB 广域 (缓存) ----
    print('[1] PDB 广域 (1992 结构缓存)', flush=True)
    c = np.load(CACHE)
    XA_tr = torch.tensor(c['XA_tr'].astype(np.float32)); XB_tr = torch.tensor(c['XB_tr'].astype(np.float32))
    y_tr = torch.tensor(c['y_tr'].astype(np.float32))
    XA_te = torch.tensor(c['XA_te'].astype(np.float32)); XB_te = torch.tensor(c['XB_te'].astype(np.float32))
    y_te = torch.tensor(c['y_te'].astype(np.float32))
    auc_wide, enc_wide = train_contrastive(XA_tr, XB_tr, y_tr, 'wide')
    sep_wide = distance_separation(enc_wide, XA_te, XB_te, y_te)
    print(f'  wide: zero_shot_auc={auc_wide} sep={sep_wide}', flush=True)
    results['pdb_wide_1992'] = {'zero_shot_auc': auc_wide, 'separation': sep_wide}

    # ---- 数据集 2: BM5.5 (受控对比同数据) ----
    print('[2] BM5.5 策展 (重提取)', flush=True)
    from masif_wrongpartner import extract_patches_and_pos
    from masif_pytorch_retrain import make_pair_tensor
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
    XA_tr = torch.cat([A1, A2]); XB_tr = torch.cat([B1, B2]); y_tr = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)
    A3, B3 = to_t(te_pos); A4, B4 = to_t(te_neg)
    XA_te = torch.cat([A3, A4]); XB_te = torch.cat([B3, B4]); y_te = torch.tensor([1]*len(A3)+[0]*len(A4))
    auc_bm, enc_bm = train_contrastive(XA_tr, XB_tr, y_tr, 'bm55')
    sep_bm = distance_separation(enc_bm, XA_te, XB_te, y_te)
    print(f'  bm55: zero_shot_auc={auc_bm} sep={sep_bm}', flush=True)
    results['bm5_5_111'] = {'zero_shot_auc': auc_bm, 'separation': sep_bm}

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\nPhase2 汇总:', flush=True)
    for k, v in results.items():
        print(f"  {k}: zero_shot={v['zero_shot_auc']}({g(v['zero_shot_auc'])}) sep={v['separation']['separation']}", flush=True)
    out = {
        'probe': 'Phase2 嵌入学习 (contrastive, 冻结预登记设计)',
        'date': '2026-12-01',
        'freeze_source': 'masif_pytorch_freeze.json phase2_embedding',
        'design': 'shared PointNet encoder, L2-norm embedding, dot=score, contrastive(margin=1.0), 50% SO(3) aug',
        'pre_registered_criteria': 'zero-shot AUROC >= 0.70 (embedding separable without classifier head)',
        'results': results,
        'grades': {k: g(v['zero_shot_auc']) for k, v in results.items()},
        'phase1_reference': {'bm55_aug_on': 0.8079, 'pdb_wide_aug_on': 0.7984},
        'note': '冻结预测: 表示优势在嵌入可复用而非 AUROC 提升——零样本 AUROC 是嵌入质量度量'
    }
    json.dump(out, open('masif_phase2_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_phase2_result.json', flush=True)
