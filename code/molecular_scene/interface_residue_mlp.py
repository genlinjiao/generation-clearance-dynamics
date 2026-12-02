#!/usr/bin/env python3
"""界面残基对判别: 接触残基对(正) vs 远距残基对(难负)
特征=氨基酸独热+原子数, 判据=test AUROC"""
import json, os, sys, math, random
from collections import defaultdict
import numpy as np
from scipy.spatial import cKDTree
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import roc_auc_score

BASE = os.path.dirname(os.path.abspath(__file__))
BM5 = os.path.join(BASE, 'calib_data', 'bm5', 'benchmark5.5', 'structures')
SEED = 20261201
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
            out[(chain, resseq)] = {'centroid': coords.mean(axis=0), 'aa1': atoms[0][3],
                                    'n_atoms': len(atoms)}
    return out


def res_feat(info):
    onehot = [0.0] * 20
    if info['aa1'] in AA_IDX: onehot[AA_IDX[info['aa1']]] = 1.0
    return onehot + [min(1.0, info['n_atoms'] / 20.0)]


def pair_feat(ra, rb):
    fa, fb = res_feat(ra), res_feat(rb)
    diff = [fa[i] - fb[i] for i in range(len(fa))]
    prod = [fa[i] * fb[i] for i in range(len(fa))]
    return fa + fb + diff + prod


def main():
    rng = random.Random(SEED)
    multi = []
    for f in sorted(os.listdir(BM5)):
        if not f.endswith('_b.pdb'): continue
        try: res = parse_residues(os.path.join(BM5, f))
        except Exception: continue
        cids = sorted(set(k[0] for k in res))
        if len(cids) >= 2: multi.append((f, res, cids))
    print(f'multi: {len(multi)}', flush=True)

    X_contact, X_far = [], []
    n_struct = 0
    for f, res, cids in multi:
        if len(cids) < 2: continue
        by_chain = defaultdict(list)
        for (chain, resseq), info in res.items():
            by_chain[chain].append((chain, resseq, info))
        if len(by_chain) < 2: continue
        chain_ids = sorted(by_chain.keys())

        # 残基质心 KD 树
        centroids = {c: np.array([res[k]['centroid'] for k in sorted(res) if k[0] == c])
                     for c in chain_ids}
        keys_by_chain = {c: sorted(k for k in res if k[0] == c) for c in chain_ids}
        trees = {c: cKDTree(centroids[c]) for c in chain_ids}

        # 接触链对: 残基质心距 ≤ 8Å
        for i, ca in enumerate(chain_ids):
            for cb in chain_ids[i+1:]:
                d, _ = trees[ca].query(centroids[cb], k=1)
                contact_mask = d <= 8.0
                if not contact_mask.any(): continue
                found_contact = True
                # 正样本: 近距残基对
                for bi in np.where(contact_mask)[0]:
                    # 找最近 A 残基
                    dd, ai = trees[ca].query(centroids[cb][bi].reshape(1,-1), k=1)
                    if dd[0] <= 8.0:
                        ka = keys_by_chain[ca][ai[0]]
                        kb = keys_by_chain[cb][bi]
                        X_contact.append(pair_feat(res[ka], res[kb]))
                # 难负: 远距残基对 (>25Å)
                far_mask = d > 25.0
                far_b = np.where(far_mask)[0][:30]
                for bi in far_b:
                    dd, ai = trees[ca].query(centroids[cb][bi].reshape(1,-1), k=1)
                    ka = keys_by_chain[ca][ai[0]]
                    kb = keys_by_chain[cb][bi]
                    if np.linalg.norm(centroids[ca][ai[0]] - centroids[cb][bi]) > 25.0:
                        X_far.append(pair_feat(res[ka], res[kb]))

        if found_contact: n_struct += 1
        if n_struct % 20 == 0:
            print(f'  {n_struct} contact={len(X_contact)} far={len(X_far)}', flush=True)

    print(f'\nstruct={n_struct} contact={len(X_contact)} far={len(X_far)}', flush=True)

    rng.shuffle(X_contact)
    rng.shuffle(X_far)
    n_te_c = int(0.2 * len(X_contact))
    n_te_f = min(int(0.2 * len(X_far)), len(X_contact) // 4)
    X_tr = np.array(X_contact[n_te_c:] + X_far[n_te_f:n_te_f + len(X_contact[n_te_c:])])
    y_tr = np.array([1] * len(X_contact[n_te_c:]) + [0] * len(X_far[n_te_f:n_te_f + len(X_contact[n_te_c:])]))
    X_te = np.array(X_contact[:n_te_c] + X_far[:n_te_f])
    y_te = np.array([1] * n_te_c + [0] * n_te_f)
    print(f'train={len(X_tr)} (pos={y_tr.sum()}) | test={len(X_te)} (pos={y_te.sum()})', flush=True)

    if len(X_te) == 0 or len(set(y_te)) < 2:
        print('ERROR'); return

    clf = MLPClassifier(hidden_layer_sizes=(64, 32), max_iter=300, random_state=SEED)
    clf.fit(X_tr, y_tr)
    auc_train = roc_auc_score(y_tr, clf.predict_proba(X_tr)[:, 1])
    auc_test = roc_auc_score(y_te, clf.predict_proba(X_te)[:, 1])
    g = 'pass' if auc_test >= 0.70 else ('partial' if auc_test >= 0.55 else 'fail')
    print(f'train AUROC: {auc_train:.4f} | test AUROC: {auc_test:.4f} | 判定: {g}')

    result = {'probe': '界面残基对判别', 'date': '2026-12-01',
              'n_struct': n_struct, 'n_contact': len(X_contact), 'n_far': len(X_far),
              'n_train': len(X_tr), 'n_test': len(X_te),
              'auroc_train': round(auc_train, 4), 'auroc_test': round(auc_test, 4), 'grade': g}
    json.dump(result, open(os.path.join(BASE, 'interface_residue_result.json'), 'w'),
              ensure_ascii=False, indent=1)
    print('written:', fp if (fp := os.path.join(BASE, 'interface_residue_result.json')) else '')


if __name__ == '__main__':
    main()
