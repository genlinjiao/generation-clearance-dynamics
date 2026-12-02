#!/usr/bin/env python3
"""难负样本: 正=同复合物 R×L 对(真界面), 难负=跨复合物 R×L 错配(同性质但非界面)
特征=链级组成描述符(无界面归属信息), 标签=是否真配对"""
import json, os, sys, math, random
from collections import Counter, defaultdict
import numpy as np
from scipy.spatial import cKDTree
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import roc_auc_score

BASE = os.path.dirname(os.path.abspath(__file__))
BM5 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
SEED = 20261201
AA_TYPE = {}
for aa in 'ALA VAL LEU ILE PHE MET TRP PRO GLY'.split(): AA_TYPE[aa] = 'hyd'
for aa in 'LYS ARG'.split(): AA_TYPE[aa] = 'pos'
for aa in 'ASP GLU'.split(): AA_TYPE[aa] = 'neg'
for aa in 'HIS SER THR ASN GLN TYR CYS'.split(): AA_TYPE[aa] = 'pol'


def parse_chain(path):
    """单文件 -> {chain_id: {'centroid': ndarray, 'features': list}}"""
    chains = defaultdict(lambda: defaultdict(list))
    for line in open(path):
        if not line.startswith('ATOM'): continue
        resn = line[17:20].strip().upper()
        if resn in ('HOH','WAT','SO4','GOL','EDO','ACE','NH2','PO4'): continue
        chain = line[21]; resseq = int(line[22:26])
        try: x,y,z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError: continue
        el = line[76:78].strip()
        if not el: el = line[13].strip()
        if el == 'H': continue
        chains[chain][resseq].append((x,y,z,el,resn))
    out = {}
    for chain, residues in chains.items():
        n_res = len(residues)
        coords = np.array([np.mean([a[:3] for a in atoms], axis=0) for atoms in residues.values()])
        centroid = coords.mean(axis=0)
        all_types = [AA_TYPE.get(atoms[0][4], 'pol') for atoms in residues.values()]
        tc = Counter(all_types)
        feats = [math.log(max(1,n_res)),
                 tc.get('hyd',0)/max(1,n_res),
                 tc.get('pos',0)/max(1,n_res),
                 tc.get('neg',0)/max(1,n_res),
                 tc.get('pol',0)/max(1,n_res)]
        # 表面树 (用于接触判定)
        tree = cKDTree(coords)
        out[chain] = {'centroid': centroid, 'features': feats,
                      'n_res': n_res, 'tree': tree, 'coords': coords}
    return out


def chains_in_contact(chainA, chainB, dist=10.0):
    d, _ = chainA['tree'].query(chainB['coords'], k=1)
    return bool((d <= dist).any())


def main():
    rng = random.Random(SEED)
    # 收集复合物 (R 文件链 + L 文件链)
    complexes = {}
    for f in sorted(os.listdir(BM5)):
        if not f.endswith('_r_b.pdb'): continue
        cid = f[:4]
        lf = f.replace('_r_b', '_l_b')
        if not os.path.exists(os.path.join(BM5, lf)): continue
        try:
            rec = parse_chain(os.path.join(BM5, f))
            lig = parse_chain(os.path.join(BM5, lf))
        except Exception: continue
        complexes[cid] = {'rec': rec, 'lig': lig}
    print(f'complexes: {len(complexes)}', flush=True)

    # 链级特征提取
    pairs_data = []  # (feat_vec, label, cid, type)
    cids = sorted(complexes.keys())

    for cid in cids:
        info = complexes[cid]
        # 每个复合物可能有多个链——取全部 R 链 × 全部 L 链
        for r_chain_id, r_data in info['rec'].items():
            for l_chain_id, l_data in info['lig'].items():
                contact = chains_in_contact(r_data, l_data, dist=10.0)
                fv = r_data['features'] + l_data['features']
                fv += [abs(r_data['features'][0] - l_data['features'][0])]  # 大小差
                pairs_data.append((fv, 1 if contact else 0, cid, 'native'))

        # 难负: 本复合物 R × 其他复合物 L (每复合物取 2 个跨复合物对)
        other_cids = [c for c in cids if c != cid]
        rng.shuffle(other_cids)
        for oc in other_cids[:2]:
            o_info = complexes[oc]
            for r_chain_id, r_data in info['rec'].items():
                for l_chain_id, l_data in o_info['lig'].items():
                    fv = r_data['features'] + l_data['features']
                    fv += [abs(r_data['features'][0] - l_data['features'][0])]
                    pairs_data.append((fv, 0, cid, 'cross'))

        # 难负: 本复合物 L × 其他复合物 R (反向)
        for oc in other_cids[:1]:
            o_info = complexes[oc]
            for l_chain_id, l_data in info['lig'].items():
                for r_chain_id, r_data in o_info['rec'].items():
                    fv = r_data['features'] + l_data['features']
                    fv += [abs(r_data['features'][0] - l_data['features'][0])]
                    pairs_data.append((fv, 0, cid, 'cross_rev'))

    n_pos = sum(1 for _, l, _, _ in pairs_data if l == 1)
    n_neg = sum(1 for _, l, _, _ in pairs_data if l == 0)
    print(f'正(接触): {n_pos} | 难负(错配): {n_neg}', flush=True)

    # 分 train/test (按复合物)
    all_cids = sorted(set(cid for _, _, cid, _ in pairs_data))
    rng.shuffle(all_cids)
    split = int(0.8 * len(all_cids))
    train_cids = set(all_cids[:split])
    test_cids = set(all_cids[split:])
    X_tr, y_tr, X_te, y_te = [], [], [], []
    for fv, label, cid, typ in pairs_data:
        if cid in train_cids:
            X_tr.append(fv); y_tr.append(label)
        else:
            X_te.append(fv); y_te.append(label)
    X_tr, y_tr = np.array(X_tr), np.array(y_tr)
    X_te, y_te = np.array(X_te), np.array(y_te)
    print(f'train: {len(X_tr)} (pos={y_tr.sum()}) | test: {len(X_te)} (pos={y_te.sum()})', flush=True)

    if len(X_te) == 0 or len(set(y_te)) < 2:
        print('ERROR: test set inadequate'); return

    clf = MLPClassifier(hidden_layer_sizes=(32, 16), max_iter=300, random_state=SEED)
    clf.fit(X_tr, y_tr)
    auc_train = roc_auc_score(y_tr, clf.predict_proba(X_tr)[:, 1])
    auc_test = roc_auc_score(y_te, clf.predict_proba(X_te)[:, 1])
    print(f'train AUROC: {auc_train:.4f}')
    print(f'test AUROC:  {auc_test:.4f}')

    if auc_test >= 0.70: g = 'pass'
    elif auc_test >= 0.55: g = 'partial'
    else: g = 'fail'
    print(f'判定: {g}')

    result = {
        'probe': '难负样本: 正=同复合物 R×L 接触对, 难负=跨复合物 R×L 错配',
        'date': '2026-12-01',
        'n_complexes': len(complexes),
        'n_pairs': len(pairs_data), 'n_pos': n_pos, 'n_neg': n_neg,
        'n_train': len(X_tr), 'n_test': len(X_te),
        'auroc_train': round(auc_train, 4), 'auroc_test': round(auc_test, 4),
        'grade': g,
        'feature_dim': X_tr.shape[1] if hasattr(X_tr, 'shape') else 0,
        'comparison_baseline': 'PPI MVP (易负) test AUROC=0.9878; 本轮难负 test AUROC 见上',
        'interpretation': ('链级组成特征可从共晶数据学习真/错配对判别——表面互补规则可学习'
                          if auc_test >= 0.55 else
                          '链级组成特征不足以判别真/错配对——需要升级为表面补丁级特征或 3D 架构'),
    }
    fp = os.path.join(BASE, 'hard_negative_result.json')
    json.dump(result, open(fp, 'w'), ensure_ascii=False, indent=1)
    print('written:', fp)


if __name__ == '__main__':
    main()
