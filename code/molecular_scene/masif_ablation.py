#!/usr/bin/env python3
"""消融实验: 冻结文件 ablation_plan 四项 (在错误伙伴难负 0.7776 基线上)
A0 基线(复训) / A1 去化学标签(4维) / A2 去位置(21维) / A3 mean-pool / A4 旋转增强on
数据提取一次缓存 npz, 五变体串行训练"""
import json, os, random, math
from collections import defaultdict
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import parse_residues, make_pair_tensor, SEED, DEVICE
from masif_wrongpartner import extract_patches_and_pos

BASE = os.path.dirname(os.path.abspath(__file__))
PDB_DIR = os.path.join(BASE, 'calib_data', 'pdb_wide')
CACHE = os.path.join(BASE, 'masif_ablation_cache.npz')


def build_cache():
    """提取一次错误伙伴负数据并缓存 (X_A, X_B, y, split)"""
    rng = random.Random(SEED)
    all_files = sorted(f for f in os.listdir(PDB_DIR)
                       if f.endswith('.pdb') and os.path.getsize(os.path.join(PDB_DIR, f)) > 1000)
    shuffled = list(all_files); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    pos = {'train': [], 'test': []}
    patches = {'train': [], 'test': []}
    for k, f in enumerate(all_files):
        try:
            pp, pool = extract_patches_and_pos(os.path.join(PDB_DIR, f))
        except Exception:
            continue
        side = 'train' if f in train_files else 'test'
        pos[side].extend(pp)
        for p in pool:
            patches[side].append((f, p))
        if (k + 1) % 400 == 0:
            print(f'  extract {k+1}/{len(all_files)}', flush=True)

    def gen_wrong_partner(plist, n):
        negs = []
        idx = list(range(len(plist)))
        for _ in range(n * 3):
            if len(negs) >= n: break
            i, j = rng.sample(idx, 2)
            if plist[i][0] == plist[j][0]: continue
            negs.append((plist[i][1], plist[j][1]))
        return negs[:n]

    n_tr = min(len(pos['train']), 12000)
    n_te = min(len(pos['test']), 3000)
    tr_pos = rng.sample(pos['train'], min(len(gen_wrong_partner(patches['train'], n_tr)), n_tr))
    tr_neg = gen_wrong_partner(patches['train'], len(tr_pos))
    te_pos = rng.sample(pos['test'], min(len(gen_wrong_partner(patches['test'], n_te)), n_te))
    te_neg = gen_wrong_partner(patches['test'], len(te_pos))

    def to_np(samples):
        A = np.stack([make_pair_tensor(a, b)[0].numpy() for a, b in samples]).astype(np.float16)
        B = np.stack([make_pair_tensor(a, b)[1].numpy() for a, b in samples]).astype(np.float16)
        return A, B

    A, B = to_np(tr_pos)
    A1, B1 = to_np(tr_neg); A2, B2 = to_np(te_pos); A3, B3 = to_np(te_neg)
    np.savez_compressed(CACHE,
        XA_tr=np.concatenate([A, A1]), XB_tr=np.concatenate([B, B1]),
        y_tr=np.concatenate([np.ones(len(A), np.int8), np.zeros(len(A1), np.int8)]),
        XA_te=np.concatenate([A2, A3]), XB_te=np.concatenate([B2, B3]),
        y_te=np.concatenate([np.ones(len(A2), np.int8), np.zeros(len(A3), np.int8)]))
    print(f'cached: train {2*len(A)} test {2*len(A2)}', flush=True)


def rand_so3():
    """随机 SO(3) 旋转矩阵 (Rodrigues 均匀采样简化: 随机轴+随机角)"""
    axis = np.random.randn(3); axis /= np.linalg.norm(axis)
    theta = np.random.uniform(0, 2 * math.pi)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(theta) * K + (1 - math.cos(theta)) * (K @ K)


class Enc(nn.Module):
    def __init__(self, in_dim, pool='max'):
        super().__init__()
        self.mlp = nn.Sequential(nn.Linear(in_dim, 64), nn.ReLU(),
                                 nn.Linear(64, 64), nn.ReLU())
        self.pool = pool
    def forward(self, x):
        h = self.mlp(x)
        return h.max(dim=1)[0] if self.pool == 'max' else h.mean(dim=1)


class PairNet(nn.Module):
    def __init__(self, in_dim, pool='max'):
        super().__init__()
        self.enc = Enc(in_dim, pool)
        self.cls = nn.Sequential(nn.Linear(192, 128), nn.ReLU(), nn.Dropout(0.3),
                                 nn.Linear(128, 32), nn.ReLU(), nn.Linear(32, 1))
    def forward(self, xA, xB):
        a, b = self.enc(xA), self.enc(xB)
        return self.cls(torch.cat([a, b, a * b], -1)).squeeze(-1)


def train_variant(name, XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te,
                  feat_cols=None, pool='max', augment=False, epochs=60):
    device = torch.device(DEVICE)
    torch.manual_seed(SEED); np.random.seed(SEED)
    A, B = XA_tr.clone(), XB_tr.clone()
    if feat_cols is not None:
        A, B = A[:, :, feat_cols], B[:, :, feat_cols]
    At, Bt = XA_te.clone(), XB_te.clone()
    if feat_cols is not None:
        At, Bt = At[:, :, feat_cols], Bt[:, :, feat_cols]
    in_dim = A.shape[-1]

    model = PairNet(in_dim, pool).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
    yt = y_tr.float()
    loader = DataLoader(TensorDataset(A, B, yt), batch_size=64, shuffle=True)

    best, pat = 0.0, 0
    for ep in range(epochs):
        model.train()
        for xA, xB, lb in loader:
            if augment:  # SO(3) 旋转作用在相对坐标列 [0:3] + 10% 点 dropout
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA = xA.clone(); xB = xB.clone()
                xA[..., :3] = xA[..., :3] @ R.T; xB[..., :3] = xB[..., :3] @ R.T
                keep = (torch.rand(xA.shape[0], xA.shape[1]) > 0.1).float().unsqueeze(-1)
                xA = xA * keep; xB = xB * keep
            xA, xB, lb = xA.to(device), xB.to(device), lb.to(device)
            opt.zero_grad()
            loss = torch.nn.functional.binary_cross_entropy_with_logits(model(xA, xB), lb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
        model.eval()
        ps, ls = [], []
        with torch.no_grad():
            for i in range(0, len(At), 256):
                p = torch.sigmoid(model(At[i:i+256].to(device), Bt[i:i+256].to(device)))
                ps.extend(p.cpu().tolist()); ls.extend(y_te[i:i+256].tolist())
        auc = roc_auc_score(ls, ps)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if pat >= 10: break
    print(f'  {name}: best_test_auc={best:.4f} (epochs={ep+1})', flush=True)
    return round(best, 4)


def main():
    if not os.path.exists(CACHE):
        print('[1] 提取+缓存数据...', flush=True)
        build_cache()
    d = np.load(CACHE)
    XA_tr = torch.tensor(d['XA_tr'].astype(np.float32))
    XB_tr = torch.tensor(d['XB_tr'].astype(np.float32))
    y_tr = torch.tensor(d['y_tr'].astype(np.float32))
    XA_te = torch.tensor(d['XA_te'].astype(np.float32))
    XB_te = torch.tensor(d['XB_te'].astype(np.float32))
    y_te = torch.tensor(d['y_te'].astype(np.float32))
    print(f'loaded: train {len(XA_tr)} test {len(XA_te)}', flush=True)

    # 列布局: [0:3]=rel_xyz, [3:23]=aa_onehot, [23]=n_atoms
    COL_GEO = [0, 1, 2, 23]                # A1 去化学
    COL_TYPE = list(range(3, 24))          # A2 去位置
    results = {}

    print('[2] A0 基线复训 (24维, max, 无增强)', flush=True)
    results['A0_baseline_retrain'] = train_variant('A0', XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te)
    print('[3] A1 去化学标签 (4维几何)', flush=True)
    results['A1_no_chemistry'] = train_variant('A1', XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, feat_cols=COL_GEO)
    print('[4] A2 去位置 (21维类型)', flush=True)
    results['A2_no_position'] = train_variant('A2', XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, feat_cols=COL_TYPE)
    print('[5] A3 mean-pool 替代 max', flush=True)
    results['A3_mean_pool'] = train_variant('A3', XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, pool='mean')
    print('[6] A4 旋转增强 on', flush=True)
    results['A4_augmentation_on'] = train_variant('A4', XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, augment=True)

    base = results['A0_baseline_retrain']
    out = {
        'probe': '消融实验: 冻结四项 (错误伙伴难负, 1992 结构)',
        'date': '2026-12-01',
        'freeze_source': 'masif_pytorch_freeze.json ablation_plan',
        'baseline_wrongpartner': 0.7776,
        'results': results,
        'deltas_vs_A0': {k: round(v - base, 4) for k, v in results.items() if k != 'A0_baseline_retrain'},
        'reading': {
            'A1<0': '化学标签有正贡献' if results['A1_no_chemistry'] < base else '化学标签非必需',
            'A2<0': '位置信息有正贡献' if results['A2_no_position'] < base else '位置信息非必需',
            'A3<0': 'max-pool 优于 mean-pool' if results['A3_mean_pool'] < base else 'mean-pool 足够',
            'A4>0': '增强有正贡献' if results['A4_augmentation_on'] > base else '增强无收益'
        }
    }
    json.dump(out, open('masif_ablation_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_ablation_result.json', flush=True)
    for k, v in results.items():
        print(f'  {k}: {v}', flush=True)


if __name__ == '__main__':
    main()
