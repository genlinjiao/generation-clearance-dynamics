#!/usr/bin/env python3
"""MaSIF 式几何深度学习: PointNet 补丁编码器 + 双补丁配对分类器 (PyTorch MPS)
数据管线: BM5.5 结合态 PDB → 残基级点云 → PointNet 嵌入 → 互补性判别
冻结: masif_pytorch_freeze.json"""
import json, os, sys, math, random, time
from collections import defaultdict, Counter
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

BASE = os.path.dirname(os.path.abspath(__file__))
BM5 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
SEED = 20261201
DEVICE = 'mps' if torch.backends.mps.is_available() else 'cpu'
AA20 = 'ACDEFGHIKLMNPQRSTVWY'
AA_IDX = {a: i for i, a in enumerate(AA20)}
AA3TO1 = {'ALA':'A','VAL':'V','LEU':'L','ILE':'I','PHE':'F','MET':'M','TRP':'W','PRO':'P',
          'GLY':'G','SER':'S','THR':'T','ASN':'N','GLN':'Q','TYR':'Y','CYS':'C',
          'LYS':'K','ARG':'R','HIS':'H','ASP':'D','GLU':'E','MSE':'M'}
MAX_POINTS = 30
FEAT_DIM = 28  # aa_onehot(20) + rel_pos(3) + n_atoms(1) + patch_type_onehot(4)

# ============================================================
# 数据提取
# ============================================================

def parse_structure(path):
    """PDB -> {(chain, resseq): {'centroid': ndarray, 'aa1': str, 'n_atoms': int}}"""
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


def group_into_patches(residues, chain_id, dist_thresh=8.0):
    """同链内按空间邻近分组残基为补丁 (DBSCAN 简化: 贪心聚类)"""
    keys = sorted(k for k in residues if k[0] == chain_id)
    if not keys: return []
    centroids = np.array([residues[k]['centroid'] for k in keys])
    tree = cKDTree(centroids)
    pairs = tree.query_pairs(r=dist_thresh)
    adj = defaultdict(set)
    for i, j in pairs:
        adj[i].add(j); adj[j].add(i)
    visited = set()
    patches = []
    for i in range(len(keys)):
        if i in visited: continue
        cluster = set()
        queue = [i]
        while queue:
            cur = queue.pop()
            if cur in visited: continue
            visited.add(cur); cluster.add(cur)
            queue.extend(adj[cur] - visited)
        cluster_res = [keys[j] for j in sorted(cluster)]
        if len(cluster_res) >= 3:
            patches_res = [residues[k] for k in cluster_res]
            centroid = np.mean([r['centroid'] for r in patches_res], axis=0)
            aa_comp = Counter(r['aa1'] for r in patches_res)
            patches.append({'chain': chain_id, 'centroid': centroid,
                            'residues': cluster_res, 'aa_comp': dict(aa_comp),
                            'n_res': len(cluster_res)})
    return patches


def patch_to_pointcloud(patch_info, residues, max_points=MAX_POINTS):
    """补丁 -> (points tensor, mask) — 每点=残基质心+特征"""
    res_list = patch_info['residues'][:max_points]
    n = len(res_list)
    points = np.zeros((max_points, FEAT_DIM), dtype=np.float32)
    mask = np.zeros(max_points, dtype=np.float32)
    centroid = patch_info['centroid']
    type_onehot = [0.0] * 4
    # 类型由残基组成投票决定
    types = Counter()
    for key in res_list:
        info = residues[key]
        aa = info['aa1']
        if aa in 'AILMFWVGP': types['hydrophobic'] += 1
        elif aa in 'KRH': types['positive'] += 1
        elif aa in 'DE': types['negative'] += 1
        else: types['polar'] += 1
    dominant = types.most_common(1)[0][0]
    for ti, tname in enumerate(['hydrophobic', 'polar', 'positive', 'negative']):
        if dominant == tname: type_onehot[ti] = 1.0

    for i, key in enumerate(res_list):
        info = residues[key]
        rel_pos = info['centroid'] - centroid
        aa_onehot = [0.0] * 20
        if info['aa1'] in AA_IDX: aa_onehot[AA_IDX[info['aa1']]] = 1.0
        nat = min(1.0, info['n_atoms'] / 20.0)
        points[i] = aa_onehot + list(rel_pos) + [nat] + type_onehot
        mask[i] = 1.0
    return torch.tensor(points), torch.tensor(mask), type_onehot


def build_dataset(max_complexes=None):
    """从 BM5.5 构建训练样本
    正: 接触链对中的补丁对 (跨链质心距 ≤ 15Å)
    难负: 同复合物非接触补丁对 (跨链质心距 > 40Å)
    返回: patches_db, pairs列表"""
    complexes = {}
    for f in sorted(os.listdir(BM5)):
        if not f.endswith('_r_b.pdb'): continue
        cid = f[:4]
        lf = f.replace('_r_b', '_l_b')
        lp = os.path.join(BM5, lf)
        rp = os.path.join(BM5, f)
        if not os.path.exists(lp): continue
        try:
            res_r = parse_structure(rp)
            res_l = parse_structure(lp)
        except Exception:
            continue
        all_res = {**res_r, **res_l}
        if len(all_res) < 20: continue
        complexes[cid] = {'res_r': res_r, 'res_l': res_l, 'all_res': all_res}

    if max_complexes:
        cids = sorted(complexes.keys())[:max_complexes]
        complexes = {c: complexes[c] for c in cids}

    pairs_db = []  # (patchA_pointcloud, patchA_mask, patchB_pointcloud, patchB_mask, label, complex_id)
    patches_db = {}  # (complex_id, chain_id, patch_idx) -> pointcloud tensors

    for cid, info in sorted(complexes.items()):
        all_res = info['all_res']
        chain_ids = sorted(set(k[0] for k in all_res))
        if len(chain_ids) < 2: continue

        # 每链提补丁
        chain_patches = {}
        for ch in chain_ids:
            ps = group_into_patches(all_res, ch, dist_thresh=8.0)
            if ps: chain_patches[ch] = ps

        if len(chain_patches) < 2: continue

        # 跨链补丁对标注
        for i, ca in enumerate(sorted(chain_patches)):
            for cb in sorted(chain_patches)[i+1:]:
                pa_list = chain_patches[ca]
                pb_list = chain_patches[cb]
                for ia, pa in enumerate(pa_list):
                    for ib, pb in enumerate(pb_list):
                        dist = float(np.linalg.norm(pa['centroid'] - pb['centroid']))
                        keyA = (cid, ca, ia)
                        keyB = (cid, cb, ib)
                        # 生成点云
                        ptA, mA, tA = patch_to_pointcloud(pa, all_res)
                        ptB, mB, tB = patch_to_pointcloud(pb, all_res)
                        patches_db[keyA] = (ptA, mA)
                        patches_db[keyB] = (ptB, mB)
                        if dist <= 15.0:
                            pairs_db.append((keyA, keyB, 1, cid, dist))
                        elif dist >= 40.0:
                            pairs_db.append((keyA, keyB, 0, cid, dist))

    return patches_db, pairs_db, len(complexes)


# ============================================================
# PyTorch Dataset
# ============================================================

class PatchPairDataset(Dataset):
    def __init__(self, pairs_subset, patches_db, augment=False):
        self.pairs = pairs_subset
        self.patches_db = patches_db
        self.augment = augment
        self.rng = np.random.RandomState(SEED)

    def __len__(self):
        return len(self.pairs)

    def __getitem__(self, idx):
        keyA, keyB, label, cid, dist = self.pairs[idx]
        ptA, mA = self.patches_db[keyA]
        ptB, mB = self.patches_db[keyB]
        if self.augment:
            ptA, mA = self._augment(ptA, mA)
            ptB, mB = self._augment(ptB, mB)
        return ptA, mA, ptB, mB, torch.tensor(label, dtype=torch.float32), dist

    def _augment(self, points, mask):
        n = int(mask.sum().item())
        if n < 3: return points, mask
        points = points.clone()
        mask = mask.clone()
        # 随机旋转 (绕 z 轴)
        theta = self.rng.uniform(0, 2 * np.pi)
        cos_t, sin_t = math.cos(theta), math.sin(theta)
        rel = points[:, 20:23]
        rot_x = rel[:, 0] * cos_t - rel[:, 1] * sin_t
        rot_y = rel[:, 0] * sin_t + rel[:, 1] * cos_t
        points[:, 20] = rot_x
        points[:, 21] = rot_y
        # 点丢弃 10% (将 mask 置零, 不物理移除)
        for i in range(n):
            if mask[i] > 0 and random.random() < 0.1:
                mask[i] = 0.0
        return points, mask


# ============================================================
# 模型
# ============================================================

class PointNetPatchEncoder(nn.Module):
    """PointNet 式补丁编码器: 共享 MLP → masked max pool → 嵌入"""
    def __init__(self, feat_dim=FEAT_DIM, embed_dim=128):
        super().__init__()
        self.mlp = nn.Sequential(
            nn.Linear(feat_dim, 64), nn.ReLU(),
            nn.Linear(64, embed_dim), nn.ReLU(),
        )

    def forward(self, points, mask):
        # points: (B, MAX_POINTS, FEAT_DIM), mask: (B, MAX_POINTS)
        B, N, D = points.shape
        x = self.mlp(points)  # (B, N, embed_dim)
        # masked max pool: 将 pad 点设为 -inf
        x = x * mask.unsqueeze(-1) + (1 - mask.unsqueeze(-1)) * (-1e9)
        emb = x.max(dim=1)[0]  # (B, embed_dim)
        return emb


class PairClassifier(nn.Module):
    def __init__(self, embed_dim=128):
        super().__init__()
        self.encoder = PointNetPatchEncoder(embed_dim=embed_dim)
        self.classifier = nn.Sequential(
            nn.Linear(embed_dim * 4, 256), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(256, 64), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(64, 1),
        )

    def forward(self, ptA, mA, ptB, mB):
        embA = self.encoder(ptA, mA)
        embB = self.encoder(ptB, mB)
        combined = torch.cat([embA, embB, embA * embB, torch.abs(embA - embB)], dim=-1)
        return self.classifier(combined).squeeze(-1)


# ============================================================
# 训练循环
# ============================================================

def train_epoch(model, loader, optimizer, device):
    model.train()
    total_loss, n_batches = 0.0, 0
    for ptA, mA, ptB, mB, labels, dist in loader:
        ptA, mA = ptA.to(device), mA.to(device)
        ptB, mB = ptB.to(device), mB.to(device)
        labels = labels.to(device)
        optimizer.zero_grad()
        pred = model(ptA, mA, ptB, mB)
        loss = F.binary_cross_entropy_with_logits(pred, labels)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        optimizer.step()
        total_loss += loss.item()
        n_batches += 1
    return total_loss / max(1, n_batches)


@torch.no_grad()
def eval_epoch(model, loader, device):
    model.eval()
    all_labels, all_scores = [], []
    for ptA, mA, ptB, mB, labels, dist in loader:
        ptA, mA = ptA.to(device), mA.to(device)
        ptB, mB = ptB.to(device), mB.to(device)
        pred = model(ptA, mA, ptB, mB)
        all_labels.extend(labels.tolist())
        all_scores.extend(torch.sigmoid(pred).cpu().tolist())
    if len(set(all_labels)) < 2:
        return None
    return roc_auc_score(all_labels, all_scores)


def main():
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    device = torch.device(DEVICE)

    freeze = json.load(open(os.path.join(BASE, 'masif_pytorch_freeze.json')))
    print(f'设备: {DEVICE} | 冻结: {freeze["probe"][:50]}', flush=True)

    # 数据
    print('[1] 提取补丁点云...', flush=True)
    patches_db, pairs_db, n_complexes = build_dataset()
    print(f'  复合物: {n_complexes} | 补丁: {len(patches_db)} | 补丁对: {len(pairs_db)}', flush=True)

    # 分正/难负
    pos_pairs = [p for p in pairs_db if p[2] == 1]
    hard_neg_pairs = [p for p in pairs_db if p[2] == 0]
    print(f'  正(接触): {len(pos_pairs)} | 难负(远距): {len(hard_neg_pairs)}', flush=True)

    # 按复合物分 train/test
    all_cids = sorted(set(p[3] for p in pairs_db))
    rng = random.Random(SEED)
    rng.shuffle(all_cids)
    split = int(0.8 * len(all_cids))
    train_cids = set(all_cids[:split])
    test_cids = set(all_cids[split:])

    train_pairs = [p for p in pairs_db if p[3] in train_cids]
    test_pairs = [p for p in pairs_db if p[3] in test_cids]
    print(f'  train: {len(train_pairs)} | test: {len(test_pairs)}', flush=True)

    # DataLoader
    train_ds = PatchPairDataset(train_pairs, patches_db, augment=True)
    test_ds = PatchPairDataset(test_pairs, patches_db, augment=False)
    train_loader = DataLoader(train_ds, batch_size=64, shuffle=True, num_workers=0)
    test_loader = DataLoader(test_ds, batch_size=64, shuffle=False, num_workers=0)

    # 模型
    print('[2] 构建 PointNet 模型...', flush=True)
    model = PairClassifier(embed_dim=128).to(device)
    n_params = sum(p.numel() for p in model.parameters() if p.requires_grad)
    print(f'  参数量: {n_params:,}', flush=True)

    optimizer = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, patience=5, factor=0.5)

    # 训练
    print('[3] MPS 训练...', flush=True)
    best_val_auc, patience_count = 0.0, 0
    for epoch in range(100):
        loss = train_epoch(model, train_loader, optimizer, device)
        val_auc = eval_epoch(model, test_loader, device)
        scheduler.step(loss)
        if val_auc and val_auc > best_val_auc:
            best_val_auc = val_auc
            patience_count = 0
        else:
            patience_count += 1
        if epoch % 10 == 0 or patience_count >= 10:
            print(f'  epoch {epoch}: loss={loss:.4f} val_auc={val_auc} best={best_val_auc:.4f} pat={patience_count}', flush=True)
        if patience_count >= 10:
            print(f'  early stopping at epoch {epoch}', flush=True)
            break

    # 最终评估
    test_auc = eval_epoch(model, test_loader, device)
    print(f'\n最终 test AUROC: {test_auc:.4f}', flush=True)

    g = ('pass' if test_auc and test_auc >= 0.70 else
         ('partial' if test_auc and test_auc >= 0.55 else 'fail'))
    print(f'判定: {g}', flush=True)

    result = {
        'probe': 'MaSIF 式几何深度学习: PointNet 补丁编码器 + 双补丁配对分类器',
        'date': '2026-12-01',
        'freeze': 'masif_pytorch_freeze.json',
        'device': DEVICE,
        'n_complexes': n_complexes, 'n_patches': len(patches_db),
        'n_pairs_train': len(train_pairs), 'n_pairs_test': len(test_pairs),
        'n_pos': len(pos_pairs), 'n_hard_neg': len(hard_neg_pairs),
        'model_params': n_params,
        'best_val_auc': round(best_val_auc, 4),
        'test_auroc': round(test_auc, 4) if test_auc else None,
        'grade': g,
        'criteria': freeze['evaluation_criteria_pre_registered'],
        'concentration_source': 'N/A (纯几何互补, 无浓度输入)',
    }
    fp = os.path.join(BASE, 'masif_pytorch_result.json')
    json.dump(result, open(fp, 'w'), ensure_ascii=False, indent=1)
    print('written:', fp, flush=True)


if __name__ == '__main__':
    main()
