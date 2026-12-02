#!/usr/bin/env python3
"""Phase2-v3 更强 encoder 嵌入通道重启 (冻结 masif_encoder_v3_freeze.json)
受控四臂: baseline(v2复训) / E1 宽encoder / E2 富特征27维 / E3 组合
判据: 零样本 AUROC >= 0.70 pass; E3 仍 <0.70 -> 表示层瓶颈确证, 嵌入通道关闭"""
import json, os, random
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from collections import defaultdict
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import SEED, DEVICE, AA3TO1
from masif_ablation import rand_so3
from masif_infonce import infonce_loss

BASE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(BASE, 'masif_ablation_cache.npz')
PDB_DIR = os.path.join(BASE, 'calib_data', 'pdb_wide')
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
CACHE27 = os.path.join(BASE, 'masif_v3_cache.npz')
HYDRO = set('AVLIMFW')
AA20 = 'ACDEFGHIKLMNPQRSTVWY'
AA_IDX = {a: i for i, a in enumerate(AA20)}


def parse_residues_v3(path):
    """残基级 + 原子统计 (gyration/hydrophobic/hetero)"""
    raw = defaultdict(lambda: defaultdict(list))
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
        if el == 'H':
            continue
        raw[chain][resseq].append((x, y, z, el))
    out = {}
    for chain, residues in raw.items():
        for resseq, atoms in residues.items():
            coords = np.array([a[:3] for a in atoms])
            els = [a[3] for a in atoms]
            n = len(atoms)
            gyr = float(np.sqrt(((coords - coords.mean(axis=0)) ** 2).sum(axis=1).mean()))
            out[(chain, resseq)] = {
                'centroid': coords.mean(axis=0), 'aa1': AA3TO1.get(resn, 'X'),
                'n_atoms': n, 'gyr': gyr,
                'hydro': sum(1 for e in els if e == 'C') / n,
                'hetero': sum(1 for e in els if e != 'C') / n,
            }
    return out


def extract_v3(path, patch_radius=12.0, max_patch=20, max_pos=60):
    """27 维点: rel_xyz(3)+aa_onehot(20)+n_atoms(1)+gyr(1)+hydro(1)+hetero(1)"""
    from scipy.spatial import cKDTree
    res = parse_residues_v3(path)
    chains = defaultdict(list)
    for (chain, resseq), info in res.items():
        chains[chain].append((chain, resseq, info))
    if len(chains) < 2:
        return [], []
    chain_ids = sorted(chains.keys())
    pos_pairs, patch_pool = [], []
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
            if len(contact) == 0:
                continue
            tree_a, tree_b = cKDTree(ca_), cKDTree(cb_)

            def patch(rl, tree, cent, ci):
                c0 = cent[ci]
                idx = tree.query_ball_point(c0, patch_radius)[:max_patch]
                pts = []
                for j in idx:
                    f = rl[j][2]
                    rel = f['centroid'] - c0
                    oh = [0.0] * 20
                    if f['aa1'] in AA_IDX:
                        oh[AA_IDX[f['aa1']]] = 1.0
                    pts.append(list(rel) + oh + [min(1.0, f['n_atoms']/20.0),
                                                min(1.0, f['gyr']/10.0),
                                                f['hydro'], f['hetero']])
                while len(pts) < max_patch:
                    pts.append(pts[-1])
                return pts[:max_patch]

            for bi in contact:
                dd, ai = ta.query(cb_[bi].reshape(1, -1), k=1)
                pa = patch(ra, tree_a, ca_, ai[0])
                pb = patch(rb, tree_b, cb_, bi)
                if len(pos_pairs) < max_pos:
                    pos_pairs.append((pa, pb))
                ka, kb = (ca, ai[0]), (cb, bi)
                if ka not in seen:
                    seen.add(ka); patch_pool.append(pa)
                if kb not in seen:
                    seen.add(kb); patch_pool.append(pb)
                if len(patch_pool) > 120:
                    return pos_pairs, patch_pool
    return pos_pairs, patch_pool


class Enc(nn.Module):
    """v3 encoder: pool='max'; width 128 (E1/E3) 或 64 (baseline/E2)"""
    def __init__(self, in_dim, embed=64, width=64):
        super().__init__()
        if width == 128:
            self.mlp = nn.Sequential(nn.Linear(in_dim, 128), nn.ReLU(),
                                     nn.Linear(128, 256), nn.ReLU())
        else:
            self.mlp = nn.Sequential(nn.Linear(in_dim, 64), nn.ReLU(),
                                     nn.Linear(64, embed), nn.ReLU())
        self.proj = nn.Identity() if width == 64 else nn.Linear(256, 128)
    def forward(self, x):
        return self.proj(self.mlp(x)).max(dim=1)[0]


def train_arm(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te, tag, width=64, tau=0.1,
              batch=128, epochs=60):
    device = torch.device(DEVICE)
    torch.manual_seed(SEED); np.random.seed(SEED)
    enc = Enc(XA_tr.shape[-1], width=width).to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    n = len(XA_tr)
    for ep in range(epochs):
        enc.train()
        perm = torch.randperm(n)
        tot = 0.0
        for i in range(0, n, batch):
            idx = perm[i:i+batch]
            xA, xB = XA_tr[idx].clone(), XB_tr[idx].clone()
            if np.random.rand() < 0.5:
                R = torch.tensor(rand_so3(), dtype=torch.float32)
                xA[..., :3] = xA[..., :3] @ R.T
                xB[..., :3] = xB[..., :3] @ R.T
            xA, xB = xA.to(device), xB.to(device)
            opt.zero_grad()
            loss = infonce_loss(F.normalize(enc(xA), dim=-1),
                                F.normalize(enc(xB), dim=-1), tau)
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
            print(f'  {tag} ep{ep}: auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break
    print(f'  {tag}: best={best:.4f}', flush=True)
    return round(best, 4)


def build_pair_sets(pos_s, neg_s, dim):
    def to_t(samples):
        A = torch.tensor(np.stack([np.array(a, dtype=np.float32) for a, b in samples]))
        B = torch.tensor(np.stack([np.array(b, dtype=np.float32) for a, b in samples]))
        return A, B
    A1, B1 = to_t(pos_s); A2, B2 = to_t(neg_s)
    return (torch.cat([A1, A2]), torch.cat([B1, B2]),
            torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32))


def main():
    device = torch.device(DEVICE)
    rng = random.Random(SEED)
    print(f'device: {device}', flush=True)
    results = {}

    # ---- E1: 现有 24 维缓存 + 宽 encoder ----
    print('[1] E1 宽 encoder (24 维缓存)', flush=True)
    c = np.load(CACHE)
    XA_tr = torch.tensor(c['XA_tr'].astype(np.float32)); XB_tr = torch.tensor(c['XB_tr'].astype(np.float32))
    y_tr = torch.tensor(c['y_tr'].astype(np.float32))
    XA_te = torch.tensor(c['XA_te'].astype(np.float32)); XB_te = torch.tensor(c['XB_te'].astype(np.float32))
    y_te = torch.tensor(c['y_te'].astype(np.float32))
    results['E1_wide_encoder'] = train_arm(XA_tr, XB_tr, y_tr, XA_te, XB_te, y_te,
                                           'E1', width=128)

    # ---- E2/E3: 27 维重提取 ----
    if not os.path.exists(CACHE27):
        print('[2] 27 维重提取 (PDB 广域)...', flush=True)
        all_files = sorted(f for f in os.listdir(PDB_DIR)
                           if f.endswith('.pdb') and os.path.getsize(os.path.join(PDB_DIR, f)) > 1000)
        shuffled = list(all_files); rng.shuffle(shuffled)
        split_n = int(0.8 * len(shuffled))
        train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])
        pos = {'train': [], 'test': []}; patches = {'train': [], 'test': []}
        for k, f in enumerate(all_files):
            try:
                pp, pool = extract_v3(os.path.join(PDB_DIR, f))
            except Exception:
                continue
            side = 'train' if f in train_files else 'test'
            pos[side].extend(pp)
            for p in pool: patches[side].append((f, p))
            if (k + 1) % 400 == 0:
                print(f'  extract {k+1}/{len(all_files)}', flush=True)

        def gen_wp(plist, n):
            negs = []; idx = list(range(len(plist)))
            for _ in range(n * 3):
                if len(negs) >= n: break
                i, j = rng.sample(idx, 2)
                if plist[i][0] == plist[j][0]: continue
                negs.append((plist[i][1], plist[j][1]))
            return negs[:n]

        n_tr = min(len(pos['train']), 12000)
        n_te = min(len(pos['test']), 3000)
        tr_pos = rng.sample(pos['train'], min(len(gen_wp(patches['train'], n_tr)), n_tr))
        tr_neg = gen_wp(patches['train'], len(tr_pos))
        te_pos = rng.sample(pos['test'], min(len(gen_wp(patches['test'], n_te)), n_te))
        te_neg = gen_wp(patches['test'], len(te_pos))
        A_tr = np.stack([np.array(a, dtype=np.float32) for a, b in tr_pos])
        B_tr = np.stack([np.array(b, dtype=np.float32) for a, b in tr_pos])
        A_trn = np.stack([np.array(a, dtype=np.float32) for a, b in tr_neg])
        B_trn = np.stack([np.array(b, dtype=np.float32) for a, b in tr_neg])
        A_te = np.stack([np.array(a, dtype=np.float32) for a, b in te_pos])
        B_te = np.stack([np.array(b, dtype=np.float32) for a, b in te_pos])
        A_ten = np.stack([np.array(a, dtype=np.float32) for a, b in te_neg])
        B_ten = np.stack([np.array(b, dtype=np.float32) for a, b in te_neg])
        np.savez_compressed(CACHE27,
            XA_tr=np.concatenate([A_tr, A_trn]), XB_tr=np.concatenate([B_tr, B_trn]),
            y_tr=np.concatenate([np.ones(len(A_tr), np.int8), np.zeros(len(A_trn), np.int8)]),
            XA_te=np.concatenate([A_te, A_ten]), XB_te=np.concatenate([B_te, B_ten]),
            y_te=np.concatenate([np.ones(len(A_te), np.int8), np.zeros(len(A_ten), np.int8)]))
        print(f'cached27: train {len(A_tr)+len(A_trn)} test {len(A_te)+len(A_ten)}', flush=True)

    d = np.load(CACHE27)
    XA_tr27 = torch.tensor(d['XA_tr'].astype(np.float32)); XB_tr27 = torch.tensor(d['XB_tr'].astype(np.float32))
    y_tr27 = torch.tensor(d['y_tr'].astype(np.float32))
    XA_te27 = torch.tensor(d['XA_te'].astype(np.float32)); XB_te27 = torch.tensor(d['XB_te'].astype(np.float32))
    y_te27 = torch.tensor(d['y_te'].astype(np.float32))
    print(f'loaded27: train {len(XA_tr27)} test {len(XA_te27)}', flush=True)

    print('[3] E2 富特征 27 维 (encoder 不变)', flush=True)
    results['E2_rich_features'] = train_arm(XA_tr27, XB_tr27, y_tr27, XA_te27, XB_te27, y_te27,
                                            'E2', width=64)
    print('[4] E3 组合 (宽 encoder + 富特征)', flush=True)
    results['E3_combined'] = train_arm(XA_tr27, XB_tr27, y_tr27, XA_te27, XB_te27, y_te27,
                                       'E3', width=128)

    # ---- BM5.5 确认 (E3 配置) ----
    print('[5] BM5.5 确认 (E3 配置)', flush=True)
    from masif_pytorch_retrain import make_pair_tensor
    files = sorted(f for f in os.listdir(BM55) if f.endswith('_r_b.pdb'))
    shuffled = list(files); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])
    pos = {'train': [], 'test': []}; patches = {'train': [], 'test': []}
    for f in files:
        try:
            pp, pool = extract_v3(os.path.join(BM55, f))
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
    XA_bm, XB_bm, y_bm = build_pair_sets(tr_pos, tr_neg, 27)
    XA_bmt, XB_bmt, y_bmt = build_pair_sets(te_pos, te_neg, 27)
    results['bm55_E3'] = train_arm(XA_bm, XB_bm, y_bm, XA_bmt, XB_bmt, y_bmt,
                                   'bm55_E3', width=128)

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print('\nv3 四臂汇总:', flush=True)
    for k, v in results.items():
        print(f'  {k}: {v} ({g(v)})', flush=True)
    e3 = results['E3_combined']
    out = {
        'probe': 'Phase2-v3 更强 encoder 四臂',
        'date': '2026-12-01',
        'freeze': 'masif_encoder_v3_freeze.json',
        'results': results, 'grades': {k: g(v) for k, v in results.items()},
        'v2_reference': {'wide_tau0.1': 0.6159, 'bm55': 0.6489},
        'criteria': '>=0.70 pass; E3<0.70 -> 表示层瓶颈确证嵌入通道关闭 (fallback 预登记)',
        'fallback_triggered': e3 < 0.70
    }
    json.dump(out, open('masif_encoder_v3_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_encoder_v3_result.json', flush=True)


if __name__ == '__main__':
    main()
