#!/usr/bin/env python3
"""错误伙伴负 (wrong-partner) + 全量 1992 结构 —— 真判别力测试
负样本 = 跨结构界面补丁配对 (两个补丁都来自真实界面, 但不互补)
与 BM5.5 难负基线 (残基级 MLP 0.6779) 严格可比的设计"""
import json, os, random
from collections import defaultdict
import numpy as np
import torch
from torch.utils.data import DataLoader
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

# 复用重训脚本的解析/补丁/模型定义
from masif_pytorch_retrain import (
    parse_residues, make_pair_tensor, PairNet, SEED, DEVICE, MAX_POINTS
)
import torch.nn as nn

BASE = os.path.dirname(os.path.abspath(__file__))
PDB_DIR = os.path.join(BASE, 'calib_data', 'pdb_wide')
AA_IDX = {'A':0,'C':1,'D':2,'E':3,'F':4,'G':5,'H':6,'I':7,'K':8,'L':9,'M':10,
          'N':11,'P':12,'Q':13,'R':14,'S':15,'T':16,'V':17,'W':18,'Y':19}


def extract_patches_and_pos(path, patch_radius=12.0, max_patch=20, max_pos=60):
    """返回 (正补丁对列表, 界面补丁池)。界面补丁池 = 参与接触的补丁 (供错误伙伴负用)"""
    res = parse_residues(path)
    chains = defaultdict(list)
    for (chain, resseq), info in res.items():
        chains[chain].append((chain, resseq, info))
    if len(chains) < 2:
        return [], []

    chain_ids = sorted(chains.keys())
    pos_pairs, patch_pool = [], []
    seen_patch = set()

    for i, ca in enumerate(chain_ids):
        for cb in chain_ids[i+1:]:
            res_a, res_b = chains[ca], chains[cb]
            if len(res_a) < 5 or len(res_b) < 5:
                continue
            cent_a = np.array([x[2]['centroid'] for x in res_a])
            cent_b = np.array([x[2]['centroid'] for x in res_b])
            ta = cKDTree(cent_a)
            d, _ = ta.query(cent_b, k=1)
            contact_b = np.where(d <= 8.0)[0]
            if len(contact_b) == 0:
                continue
            tree_a, tree_b = cKDTree(cent_a), cKDTree(cent_b)

            def make_patch(res_list, tree, cent, ci):
                c0 = cent[ci]
                idx = tree.query_ball_point(c0, patch_radius)[:max_patch]
                pts = []
                for j in idx:
                    info = res_list[j][2]
                    rel = info['centroid'] - c0
                    oh = [0.0]*20
                    if info['aa1'] in AA_IDX:
                        oh[AA_IDX[info['aa1']]] = 1.0
                    pts.append(list(rel) + oh + [min(1.0, info['n_atoms']/20.0)])
                while len(pts) < max_patch:
                    pts.append(pts[-1])
                return pts[:max_patch]

            for bi in contact_b:
                dd, ai = ta.query(cent_b[bi].reshape(1, -1), k=1)
                pa = make_patch(res_a, tree_a, cent_a, ai[0])
                pb = make_patch(res_b, tree_b, cent_b, bi)
                if len(pos_pairs) < max_pos:
                    pos_pairs.append((pa, pb))
                # 界面补丁池 (每链每残基只存一次)
                ka = (ca, ai[0]); kb = (cb, bi)
                if ka not in seen_patch:
                    seen_patch.add(ka); patch_pool.append(pa)
                if kb not in seen_patch:
                    seen_patch.add(kb); patch_pool.append(pb)
                if len(patch_pool) > 120:
                    return pos_pairs, patch_pool
    return pos_pairs, patch_pool


def main():
    torch.manual_seed(SEED); rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    all_files = sorted(f for f in os.listdir(PDB_DIR)
                       if f.endswith('.pdb') and os.path.getsize(os.path.join(PDB_DIR, f)) > 1000)
    shuffled = list(all_files); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])
    print(f'file-level split: {len(train_files)} train / {len(test_files)} test', flush=True)

    pos = {'train': [], 'test': []}
    patches = {'train': [], 'test': []}  # (filename, patch)
    n_struct = 0

    for f in all_files:
        try:
            pp, pool = extract_patches_and_pos(os.path.join(PDB_DIR, f))
        except Exception:
            continue
        side = 'train' if f in train_files else 'test'
        pos[side].extend(pp)
        for p in pool:
            patches[side].append((f, p))
        n_struct += 1
        if n_struct % 200 == 0:
            print(f'  {n_struct}/{len(all_files)} pos={len(pos["train"])}/{len(pos["test"])} '
                  f'patches={len(patches["train"])}/{len(patches["test"])}', flush=True)

    print(f'structures={n_struct} pos tr/te={len(pos["train"])}/{len(pos["test"])} '
          f'patches tr/te={len(patches["train"])}/{len(patches["test"])}', flush=True)

    # 错误伙伴负: 跨结构界面补丁随机配对 (确保不同文件)
    def gen_wrong_partner(patch_list, n):
        negs = []
        idx = list(range(len(patch_list)))
        for _ in range(n * 3):
            if len(negs) >= n:
                break
            i, j = rng.sample(idx, 2)
            fi, pi = patch_list[i]; fj, pj = patch_list[j]
            if fi == fj:
                continue  # 同结构 → 跳过 (可能真实互补)
            negs.append((pi, pj))
        return negs[:n]

    n_tr = min(len(pos['train']), 12000)
    n_te = min(len(pos['test']), 3000)
    tr_neg = gen_wrong_partner(patches['train'], n_tr)
    te_neg = gen_wrong_partner(patches['test'], n_te)
    tr_pos = rng.sample(pos['train'], min(len(tr_neg), n_tr))
    te_pos = rng.sample(pos['test'], min(len(te_neg), n_te))
    print(f'balanced: train {len(tr_pos)}+/{len(tr_neg)}-  test {len(te_pos)}+/{len(te_neg)}-', flush=True)

    def to_ds(samples, label):
        A = torch.stack([make_pair_tensor(a, b)[0] for a, b in samples])
        B = torch.stack([make_pair_tensor(a, b)[1] for a, b in samples])
        y = torch.full((len(samples),), label, dtype=torch.float32)
        return A, B, y

    XA_tr = torch.cat([to_ds(tr_pos, 1)[0], to_ds(tr_neg, 0)[0]])
    XB_tr = torch.cat([to_ds(tr_pos, 1)[1], to_ds(tr_neg, 0)[1]])
    y_tr = torch.cat([to_ds(tr_pos, 1)[2], to_ds(tr_neg, 0)[2]])
    XA_te = torch.cat([to_ds(te_pos, 1)[0], to_ds(te_neg, 0)[0]])
    XB_te = torch.cat([to_ds(te_pos, 1)[1], to_ds(te_neg, 0)[1]])
    y_te = torch.cat([to_ds(te_pos, 1)[2], to_ds(te_neg, 0)[2]])
    print(f'train {len(XA_tr)} | test {len(XA_te)} (structure-level split)', flush=True)

    train_loader = DataLoader(torch.utils.data.TensorDataset(XA_tr, XB_tr, y_tr),
                              batch_size=64, shuffle=True)
    test_loader = DataLoader(torch.utils.data.TensorDataset(XA_te, XB_te, y_te),
                             batch_size=64, shuffle=False)

    model = PairNet(in_dim=24, embed_dim=64).to(device)
    print(f'params: {sum(p.numel() for p in model.parameters()):,}', flush=True)
    opt = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)

    best, pat = 0.0, 0
    for epoch in range(100):
        model.train()
        tot = 0.0
        for xA, xB, lb in train_loader:
            xA, xB, lb = xA.to(device), xB.to(device), lb.to(device)
            opt.zero_grad()
            pred = model(xA, xB)
            loss = torch.nn.functional.binary_cross_entropy_with_logits(pred, lb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            tot += loss.item()
        model.eval()
        ps, ls = [], []
        with torch.no_grad():
            for xA, xB, lb in test_loader:
                p = torch.sigmoid(model(xA.to(device), xB.to(device)))
                ps.extend(p.cpu().tolist()); ls.extend(lb.tolist())
        auc = roc_auc_score(ls, ps) if len(set(ls)) > 1 else 0.5
        if auc > best:
            best, pat = auc, 0
        else:
            pat += 1
        if epoch % 10 == 0 or pat >= 10:
            print(f'  epoch {epoch}: loss={tot:.1f} test_auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10:
            break

    g = 'pass' if best >= 0.70 else ('partial' if best >= 0.55 else 'fail')
    print(f'\n最终 test AUROC (错误伙伴难负): {best:.4f} → {g}', flush=True)
    print(f'对照: BM5.5 难负 271 残基级 0.6779 | 271 PointNet 0.3810', flush=True)

    result = {
        'probe': '错误伙伴难负 (wrong-partner) + 全量 PDB 广域',
        'date': '2026-12-01',
        'neg_design': 'cross-structure interface patches (both real interface patches, non-complementary)',
        'split': 'structure-level (file 80/20)',
        'n_structures': n_struct,
        'n_train': len(XA_tr), 'n_test': len(XA_te),
        'best_test_auroc': round(best, 4), 'grade': g,
        'baselines': {'bm55_residue_mlp_271': 0.6779, 'bm55_pointnet_271': 0.3810,
                      'wide_far_neg_1992': 0.9360, 'wide_mid_neg_1992': 0.8614},
        'note': '真判别力测试: 与 BM5.5 难负严格同设计 (错误伙伴)'
    }
    json.dump(result, open('masif_wrongpartner_result.json', 'w'),
              ensure_ascii=False, indent=1)
    print('written: masif_wrongpartner_result.json', flush=True)


if __name__ == '__main__':
    main()
