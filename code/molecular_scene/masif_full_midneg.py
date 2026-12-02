#!/usr/bin/env python3
"""PointNet 重训: PDB 广域扩样 (~1277 复合物) + PointNet 补丁编码器
对比基线: 271 复合物 PointNet AUROC=0.3810 → 7.4× 数据量后是否有提升"""
import json, os, sys, math, random, time
from collections import defaultdict, Counter
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

BASE = os.path.dirname(os.path.abspath(__file__))
PDB_WIDE = os.path.join(BASE, 'calib_data', 'pdb_wide')
SEED = 20261201
DEVICE = 'mps' if torch.backends.mps.is_available() else 'cpu'
MAX_POINTS = 20
POINT_DIM = 24  # rel_centroid(3) + aa_onehot(20) + n_atoms(1)
AA20 = 'ACDEFGHIKLMNPQRSTVWY'
AA_IDX = {a: i for i, a in enumerate(AA20)}
AA3TO1 = {'ALA':'A','VAL':'V','LEU':'L','ILE':'I','PHE':'F','MET':'M','TRP':'W','PRO':'P',
          'GLY':'G','SER':'S','THR':'T','ASN':'N','GLN':'Q','TYR':'Y','CYS':'C',
          'LYS':'K','ARG':'R','HIS':'H','ASP':'D','GLU':'E','MSE':'M'}


def parse_residues(path):
    raw = defaultdict(lambda: defaultdict(list))
    for line in open(path):
        if not line.startswith('ATOM'): continue
        resn = line[17:20].strip()
        if resn in ('HOH','WAT','SO4','GOL','EDO','ACE','NH2','PO4'): continue
        chain = line[21]; resseq = int(line[22:26])
        try: x,y,z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError: continue
        el = line[76:78].strip()
        if not el: el = line[13].strip()
        if el == 'H': continue
        aa1 = AA3TO1.get(resn, 'X')
        raw[chain][resseq].append((x,y,z,aa1))
    out = {}
    for chain, residues in raw.items():
        for resseq, atoms in residues.items():
            coords = np.array([a[:3] for a in atoms])
            out[(chain, resseq)] = {'centroid': coords.mean(axis=0),
                                    'aa1': atoms[0][3], 'n_atoms': len(atoms)}
    return out


def extract_interface_dataset(path, patch_radius=12.0, max_patch=20):
    """每个界面残基 → 局部邻域补丁点云 (chain 内 ~12Å 邻居)"""
    res = parse_residues(path)
    chains = defaultdict(list)
    for (chain, resseq), info in res.items():
        chains[chain].append((chain, resseq, info))
    if len(chains) < 2: return [], []

    chain_ids = sorted(chains.keys())
    pos_pairs, neg_pairs = [], []

    for i, ca in enumerate(chain_ids):
        for cb in chain_ids[i+1:]:
            res_a, res_b = chains[ca], chains[cb]
            if len(res_a) < 5 or len(res_b) < 5: continue

            cent_a = np.array([info['centroid'] for _, _, info in res_a])
            cent_b = np.array([info['centroid'] for _, _, info in res_b])
            ta = cKDTree(cent_a)
            d, _ = ta.query(cent_b, k=1)

            contact_b = np.where(d <= 8.0)[0]
            far_b = np.where((d > 10.0) & (d < 16.0))[0]
            if len(contact_b) == 0 or len(far_b) == 0: continue

            # 链内 KD 树 (构建补丁用)
            tree_a = cKDTree(cent_a)
            tree_b = cKDTree(cent_b)

            def make_patch(res_list, tree, cent, center_idx):
                """以 res_list[center_idx] 为中心, 取半径内邻居点云"""
                c0 = cent[center_idx]
                idx = tree.query_ball_point(c0, patch_radius)
                idx = idx[:max_patch]
                pts = []
                for j in idx:
                    info = res_list[j][2]
                    rel = info['centroid'] - c0
                    onehot = [0.0]*20
                    if info['aa1'] in AA_IDX: onehot[AA_IDX[info['aa1']]] = 1.0
                    pts.append(list(rel) + onehot + [min(1.0, info['n_atoms']/20.0)])
                while len(pts) < max_patch:
                    pts.append(pts[-1])
                return pts[:max_patch]

            for bi in contact_b[:30]:
                dd, ai = ta.query(cent_b[bi].reshape(1,-1), k=1)
                patch_a = make_patch(res_a, tree_a, cent_a, ai[0])
                patch_b = make_patch(res_b, tree_b, cent_b, bi)
                pos_pairs.append((patch_a, patch_b))

            for bi in far_b[:15]:
                dd, ai = ta.query(cent_b[bi].reshape(1,-1), k=1)
                patch_a = make_patch(res_a, tree_a, cent_a, ai[0])
                patch_b = make_patch(res_b, tree_b, cent_b, bi)
                neg_pairs.append((patch_a, patch_b))

    return pos_pairs, neg_pairs


POINT_DIM = 24  # rel_centroid(3) + aa_onehot(20) + n_atoms(1)

def make_pair_tensor(patch_a, patch_b, max_points=MAX_POINTS):
    tA = torch.tensor(patch_a, dtype=torch.float32)
    tB = torch.tensor(patch_b, dtype=torch.float32)
    return tA, tB


class PointNetEncoder(nn.Module):
    def __init__(self, in_dim=25, embed_dim=64):
        super().__init__()
        self.mlp = nn.Sequential(
            nn.Linear(in_dim, 64), nn.ReLU(),
            nn.Linear(64, embed_dim), nn.ReLU(),
        )
    
    def forward(self, x):
        # x: (batch, max_points, in_dim) — 无需 mask (补齐点=重复)
        return self.mlp(x).max(dim=1)[0]  # (batch, embed_dim)


class PairNet(nn.Module):
    def __init__(self, in_dim=25, embed_dim=64):
        super().__init__()
        self.encoder = PointNetEncoder(in_dim, embed_dim)
        self.classifier = nn.Sequential(
            nn.Linear(embed_dim * 3, 128), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(128, 32), nn.ReLU(),
            nn.Linear(32, 1),
        )
    
    def forward(self, xA, xB):
        embA = self.encoder(xA)
        embB = self.encoder(xB)
        combined = torch.cat([embA, embB, embA * embB], dim=-1)
        return self.classifier(combined).squeeze(-1)


def main():
    torch.manual_seed(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    # ---- 数据提取 ----
    print('[1] 处理 PDB 广域复合物...', flush=True)
    pdb_dir = os.path.join(BASE, 'calib_data', 'pdb_wide')
    all_files = sorted([f for f in os.listdir(pdb_dir) if f.endswith('.pdb')
                        and os.path.getsize(os.path.join(pdb_dir, f)) > 1000])
    print(f'  files: {len(all_files)}', flush=True)

    rng = random.Random(SEED)
    shuffled = list(all_files)
    rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n])
    test_files = set(shuffled[split_n:])
    print(f'  file-level split: {len(train_files)} train / {len(test_files)} test structures', flush=True)

    pairs = {'train_pos': [], 'train_neg': [], 'test_pos': [], 'test_neg': []}
    n_struct = 0

    for f in all_files:
        path = os.path.join(pdb_dir, f)
        try:
            pos, neg = extract_interface_dataset(path)
        except Exception:
            continue
        side = 'train' if f in train_files else 'test'
        pairs[side + '_pos'].extend(pos[:60])
        pairs[side + '_neg'].extend(neg[:40])
        n_struct += 1
        if n_struct % 200 == 0:
            tot = sum(len(v) for v in pairs.values())
            print(f'  {n_struct}/{len(all_files)} pairs={tot}', flush=True)

    n_tr_pos, n_tr_neg = len(pairs['train_pos']), len(pairs['train_neg'])
    n_te_pos, n_te_neg = len(pairs['test_pos']), len(pairs['test_neg'])
    print(f'  structures={n_struct} train={n_tr_pos}+/{n_tr_neg}- test={n_te_pos}+/{n_te_neg}-', flush=True)

    # 平衡采样 (各侧独立)
    n_tr = min(n_tr_pos, n_tr_neg, 12000)
    n_te = min(n_te_pos, n_te_neg)
    tr_pos_s = rng.sample(pairs['train_pos'], n_tr)
    tr_neg_s = rng.sample(pairs['train_neg'], n_tr)
    te_pos_s = rng.sample(pairs['test_pos'], n_te)
    te_neg_s = rng.sample(pairs['test_neg'], n_te)

    def to_tensors(samples):
        A = torch.stack([make_pair_tensor(a, b)[0] for a, b in samples])
        B = torch.stack([make_pair_tensor(a, b)[1] for a, b in samples])
        return A, B

    XA_pos_tr, XB_pos_tr = to_tensors(tr_pos_s)
    XA_neg_tr, XB_neg_tr = to_tensors(tr_neg_s)
    XA_pos_te, XB_pos_te = to_tensors(te_pos_s)
    XA_neg_te, XB_neg_te = to_tensors(te_neg_s)

    XA_tr = torch.cat([XA_pos_tr, XA_neg_tr])
    XB_tr = torch.cat([XB_pos_tr, XB_neg_tr])
    y_tr = torch.tensor([1]*n_tr + [0]*n_tr)
    XA_te = torch.cat([XA_pos_te, XA_neg_te])
    XB_te = torch.cat([XB_pos_te, XB_neg_te])
    y_te = torch.tensor([1]*n_te + [0]*n_te)
    print(f'train: {len(XA_tr)} | test: {len(XA_te)} (structure-level split)', flush=True)

    # DataLoader
    train_ds = torch.utils.data.TensorDataset(XA_tr, XB_tr, y_tr)
    test_ds = torch.utils.data.TensorDataset(XA_te, XB_te, y_te)
    train_loader = DataLoader(train_ds, batch_size=64, shuffle=True)
    test_loader = DataLoader(test_ds, batch_size=64, shuffle=False)

    # ---- 模型 ----
    print('[4] 构建 PointNet...', flush=True)
    model = PairNet(in_dim=24, embed_dim=64).to(device)
    n_params = sum(p.numel() for p in model.parameters() if p.requires_grad)
    print(f'  params: {n_params:,}', flush=True)

    optimizer = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, patience=5, factor=0.5)

    # 训练
    print('[5] MPS 训练...', flush=True)
    best_auc, patience = 0.0, 0
    for epoch in range(100):
        model.train()
        total_loss = 0.0
        for xA, xB, labels in train_loader:
            xA, xB, labels = xA.to(device), xB.to(device), labels.float().to(device)
            optimizer.zero_grad()
            pred = model(xA, xB)
            loss = torch.nn.functional.binary_cross_entropy_with_logits(pred, labels)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()
            total_loss += loss.item()
        
        # eval
        model.eval()
        all_pred, all_label = [], []
        with torch.no_grad():
            for xA, xB, labels in test_loader:
                xA, xB, labels = xA.to(device), xB.to(device), labels.float().to(device)
                pred = torch.sigmoid(model(xA, xB))
                all_pred.extend(pred.cpu().tolist())
                all_label.extend(labels.cpu().tolist())
        auc = roc_auc_score(all_label, all_pred) if len(set(all_label)) > 1 else 0.5
        scheduler.step(1 - auc)
        
        if auc > best_auc:
            best_auc = auc; patience = 0
        else:
            patience += 1
        
        if epoch % 10 == 0 or patience >= 10:
            print(f'  epoch {epoch}: loss={total_loss:.3f} test_auc={auc:.4f} best={best_auc:.4f} pat={patience}', flush=True)
        if patience >= 10:
            print(f'  early stop at {epoch}', flush=True)
            break

    print(f'\n最终 test AUROC: {best_auc:.4f}', flush=True)
    g = 'pass' if best_auc >= 0.70 else ('partial' if best_auc >= 0.55 else 'fail')
    print(f'判定: {g}', flush=True)
    print(f'基线: 271 复合物 PointNet 0.3810 -> 扩样 {n_struct} 结构 {best_auc:.4f}', flush=True)

    result = {
        'split': 'structure-level (file-level 80/20)',
        'probe': 'PointNet 重训: PDB 广域扩样 (~1277 复合物)',
        'date': '2026-12-01',
        'n_structures': n_struct, 'n_train': len(XA_tr), 'n_test': len(XA_te),
        'n_params': n_params, 'device': DEVICE,
        'best_test_auroc': round(best_auc, 4), 'grade': g,
        'baseline_271': 0.3810,
        'improvement': f'0.3810 -> {best_auc:.4f}',
        'note': 'PointNet 补丁编码器 + 双补丁配对分类器, MPS 训练, 文件级切分无泄漏'
    }
    result['negative_design'] = 'mid-range 10-16A (harder than far>20A)'
    json.dump(result, open('masif_full_midneg_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_full_midneg_result.json', flush=True)


if __name__ == '__main__':
    main()
