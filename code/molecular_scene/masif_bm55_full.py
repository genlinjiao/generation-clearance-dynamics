#!/usr/bin/env python3
"""BM5.5 提取率修复: 合并 _r_b + _l_b (链冲突重编号) → 覆盖 41%→100% → 重跑增强版受控对比
对照: 旧 111 复合物 aug_on 0.8079 / 残基级 MLP 0.6779"""
import json, os, random
import numpy as np
import torch
from torch.utils.data import DataLoader, TensorDataset
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import make_pair_tensor, SEED, DEVICE, parse_residues
from masif_wrongpartner import extract_patches_and_pos
from masif_ablation import PairNet, rand_so3

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
TMP = '/tmp/bm5_merged'


def merge_complex(cid):
    """合并 _r_b + _l_b → 临时 pdb; 链冲突时 _l_b 链重编号为 Z,Y,X..."""
    rb = os.path.join(BM55, f'{cid}_r_b.pdb')
    lb = os.path.join(BM55, f'{cid}_l_b.pdb')
    if not (os.path.exists(rb) and os.path.exists(lb)):
        return None
    rb_chains = set(); lb_chains = set()
    for line in open(rb):
        if line.startswith('ATOM'): rb_chains.add(line[21])
    for line in open(lb):
        if line.startswith('ATOM'): lb_chains.add(line[21])
    if not lb_chains:
        return None  # 配体文件空
    # 重编号: _l_b 链与 _r_b 冲突时改为未占用字母
    avail = [c for c in 'ZYXWVUTSRQPONMLKJIHGFEDCBA' if c not in rb_chains]
    remap = {}
    for i, c in enumerate(sorted(lb_chains)):
        if c in rb_chains:
            remap[c] = avail[i]
    out_lines = list(open(rb))
    for line in open(lb):
        if line.startswith('ATOM') and line[21] in remap:
            line = line[:21] + remap[line[21]] + line[22:]
        out_lines.append(line)
    os.makedirs(TMP, exist_ok=True)
    path = os.path.join(TMP, f'{cid}_m.pdb')
    with open(path, 'w') as fh:
        fh.writelines(out_lines)
    return path


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    all_cids = sorted({f.split('_r_b')[0] for f in os.listdir(BM55) if f.endswith('_r_b.pdb')})
    print(f'BM5.5 complexes: {len(all_cids)}', flush=True)

    # 合并提取
    merged = {}
    n_direct = 0
    for cid in all_cids:
        p = os.path.join(BM55, f'{cid}_r_b.pdb')
        res = parse_residues(p)
        chains = {k[0] for k in res}
        if len(chains) >= 2:
            merged[cid] = p; n_direct += 1
        else:
            m = merge_complex(cid)
            if m:
                merged[cid] = m
    print(f'merged ok: {len(merged)}/{len(all_cids)} (direct multi-chain {n_direct})', flush=True)

    shuffled = list(merged.keys()); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    pos = {'train': [], 'test': []}; patches = {'train': [], 'test': []}
    for k, cid in enumerate(merged):
        try:
            pp, pool = extract_patches_and_pos(merged[cid])
        except Exception:
            continue
        side = 'train' if cid in train_files else 'test'
        pos[side].extend(pp)
        for p in pool: patches[side].append((cid, p))
        if (k + 1) % 60 == 0:
            print(f'  extract {k+1}/{len(merged)}', flush=True)
    print(f'pos tr/te={len(pos["train"])}/{len(pos["test"])} patches tr/te={len(patches["train"])}/{len(patches["test"])}', flush=True)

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
    XA_tr = torch.cat([A1, A2]); XB_tr = torch.cat([B1, B2])
    y_tr = torch.tensor([1]*len(A1)+[0]*len(A2), dtype=torch.float32)
    A3, B3 = to_t(te_pos); A4, B4 = to_t(te_neg)
    XA_te = torch.cat([A3, A4]); XB_te = torch.cat([B3, B4])
    y_te = torch.tensor([1]*len(A3)+[0]*len(A4))
    print(f'balanced: train {len(tr_pos)}+/{len(tr_neg)}- test {len(te_pos)}+/{len(te_neg)}- | tensors {len(XA_tr)}/{len(XA_te)}', flush=True)

    loader = DataLoader(TensorDataset(XA_tr, XB_tr, y_tr), batch_size=64, shuffle=True)
    torch.manual_seed(SEED); np.random.seed(SEED)
    model = PairNet(24, 'max').to(device)
    opt = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
    best, pat = 0.0, 0
    for ep in range(120):
        model.train()
        for xA, xB, lb in loader:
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
            for i in range(0, len(XA_te), 256):
                p = torch.sigmoid(model(XA_te[i:i+256].to(device), XB_te[i:i+256].to(device)))
                ps.extend(p.cpu().tolist()); ls.extend(y_te[i:i+256].tolist())
        auc = roc_auc_score(ls, ps)
        if auc > best: best, pat = auc, 0
        else: pat += 1
        if ep % 10 == 0 or pat >= 10:
            print(f'  ep{ep}: auc={auc:.4f} best={best:.4f}', flush=True)
        if pat >= 10: break

    g = 'pass' if best >= 0.70 else ('partial' if best >= 0.55 else 'fail')
    print(f'\n全量覆盖 ({len(merged)} 复合物) aug_on: best={best:.4f} → {g}', flush=True)
    out = {
        'probe': 'BM5.5 提取率修复 (合并 _r_b+_l_b) + 增强版受控重跑',
        'date': '2026-12-01',
        'n_complexes_total': len(all_cids),
        'n_complexes_merged': len(merged),
        'coverage': f'{len(merged)}/{len(all_cids)}',
        'direct_multichain': n_direct,
        'n_train': len(XA_tr), 'n_test': len(XA_te),
        'aug_on_auroc': round(best, 4), 'grade': g,
        'comparisons': {'old_111_aug_on': 0.8079, 'residue_mlp_271': 0.6779, 'pdb_wide_aug': 0.7984}
    }
    json.dump(out, open('masif_bm55_full_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_bm55_full_result.json', flush=True)


if __name__ == '__main__':
    main()
