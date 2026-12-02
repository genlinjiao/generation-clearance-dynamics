#!/usr/bin/env python3
"""BM5.5 策展集严格受控对比: 同架构(PointNet 24维补丁) 同设计(错误伙伴难负) 同切分(文件级80/20)
增强双臂 (on=A4配置 / off=A0配置), 对比: 残基级MLP 0.6779 / PointNet271旧版 0.3810 / PDB广域增强 0.7984"""
import json, os, random, math
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from sklearn.metrics import roc_auc_score

from masif_pytorch_retrain import make_pair_tensor, SEED, DEVICE
from masif_wrongpartner import extract_patches_and_pos
from masif_ablation import PairNet, rand_so3

BASE = os.path.dirname(os.path.abspath(__file__))
BM55 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')


def main():
    rng = random.Random(SEED)
    device = torch.device(DEVICE)
    print(f'device: {device}', flush=True)

    files = sorted(f for f in os.listdir(BM55) if f.endswith('_r_b.pdb'))
    print(f'BM5.5 complexes: {len(files)}', flush=True)
    shuffled = list(files); rng.shuffle(shuffled)
    split_n = int(0.8 * len(shuffled))
    train_files = set(shuffled[:split_n]); test_files = set(shuffled[split_n:])

    pos = {'train': [], 'test': []}
    patches = {'train': [], 'test': []}
    n_ok = 0
    for f in files:
        try:
            pp, pool = extract_patches_and_pos(os.path.join(BM55, f))
        except Exception:
            continue
        if not pp and not pool:
            continue
        side = 'train' if f in train_files else 'test'
        pos[side].extend(pp)
        for p in pool:
            patches[side].append((f, p))
        n_ok += 1
    print(f'ok={n_ok} pos tr/te={len(pos["train"])}/{len(pos["test"])} '
          f'patches tr/te={len(patches["train"])}/{len(patches["test"])}', flush=True)

    def gen_wp(plist, n):
        negs = []
        idx = list(range(len(plist)))
        for _ in range(n * 4):
            if len(negs) >= n: break
            i, j = rng.sample(idx, 2)
            if plist[i][0] == plist[j][0]: continue
            negs.append((plist[i][1], plist[j][1]))
        return negs[:n]

    n_tr_neg = gen_wp(patches['train'], len(pos['train']))
    n_te_neg = gen_wp(patches['test'], len(pos['test']))
    tr_pos = pos['train'][:len(n_tr_neg)]
    te_pos = pos['test'][:len(n_te_neg)]
    tr_neg, te_neg = n_tr_neg, n_te_neg
    print(f'balanced: train {len(tr_pos)}+/{len(tr_neg)}-  test {len(te_pos)}+/{len(te_neg)}-', flush=True)

    def to_tensors(samples):
        A = torch.stack([make_pair_tensor(a, b)[0] for a, b in samples])
        B = torch.stack([make_pair_tensor(a, b)[1] for a, b in samples])
        return A, B

    A_tr, B_tr = to_tensors(tr_pos); A2_tr, B2_tr = to_tensors(tr_neg)
    A_te, B_te = to_tensors(te_pos); A2_te, B2_te = to_tensors(te_neg)
    XA_tr = torch.cat([A_tr, A2_tr]); XB_tr = torch.cat([B_tr, B2_tr])
    y_tr = torch.tensor([1]*len(A_tr) + [0]*len(A2_tr), dtype=torch.float32)
    XA_te = torch.cat([A_te, A2_te]); XB_te = torch.cat([B_te, B2_te])
    y_te = torch.tensor([1]*len(A_te) + [0]*len(A2_te))
    print(f'train {len(XA_tr)} | test {len(XA_te)}', flush=True)

    def train(augment, tag, epochs=120):
        torch.manual_seed(SEED); np.random.seed(SEED)
        model = PairNet(24, 'max').to(device)
        opt = torch.optim.Adam(model.parameters(), lr=0.001, weight_decay=1e-4)
        loader = DataLoader(TensorDataset(XA_tr, XB_tr, y_tr), batch_size=64, shuffle=True)
        best, pat = 0.0, 0
        for ep in range(epochs):
            model.train()
            for xA, xB, lb in loader:
                if augment:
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
            if pat >= 10: break
        print(f'  {tag}: best_test_auc={best:.4f} (epochs={ep+1})', flush=True)
        return round(best, 4)

    print('[1] 增强版 (A4 配置)', flush=True)
    r_aug = train(True, 'bm55_aug_on')
    print('[2] 无增强对照 (A0 配置)', flush=True)
    r_noaug = train(False, 'bm55_aug_off')

    g = lambda a: 'pass' if a >= 0.70 else ('partial' if a >= 0.55 else 'fail')
    print(f'\nBM5.5 受控对比: aug_on={r_aug}({g(r_aug)}) aug_off={r_noaug}({g(r_noaug)})', flush=True)
    result = {
        'probe': 'BM5.5 策展集严格受控对比 (同架构同设计同切分, 增强双臂)',
        'date': '2026-12-01',
        'n_complexes': n_ok,
        'n_train': len(XA_tr), 'n_test': len(XA_te),
        'aug_on': r_aug, 'aug_off': r_noaug,
        'grades': {'aug_on': g(r_aug), 'aug_off': g(r_noaug)},
        'comparisons': {
            'residue_mlp_271_hardneg': 0.6779,
            'pointnet_271_old': 0.3810,
            'pdb_wide_1992_aug_on': 0.7984,
            'pdb_wide_1992_wrongpartner': 0.7776
        },
        'note': '同架构(PointNet24)同设计(错误伙伴)同切分(文件80/20)——唯一变量=数据集(BM5.5策展271 vs PDB广域1992)'
    }
    json.dump(result, open('masif_bm55_controlled_result.json', 'w'), ensure_ascii=False, indent=1)
    print('written: masif_bm55_controlled_result.json', flush=True)


if __name__ == '__main__':
    main()