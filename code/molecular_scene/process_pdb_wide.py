#!/usr/bin/env python3
"""PDB 广域扩样处理: 并行解析 ~2000 复合物 → 接触残基对 → 扩展训练集"""
import json, os, sys, math, random, time
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
PDB_WIDE = os.path.join(BASE, 'calib_data', 'pdb_wide')
OUT = os.path.join(BASE, 'pdb_wide_dataset.npz')
SEED = 20261201
AA20 = 'ACDEFGHIKLMNPQRSTVWY'
AA_IDX = {a: i for i, a in enumerate(AA20)}
AA3TO1 = {'ALA':'A','VAL':'V','LEU':'L','ILE':'I','PHE':'F','MET':'M','TRP':'W','PRO':'P',
          'GLY':'G','SER':'S','THR':'T','ASN':'N','GLN':'Q','TYR':'Y','CYS':'C',
          'LYS':'K','ARG':'R','HIS':'H','ASP':'D','GLU':'E','MSE':'M'}
CONTACT_DIST = 8.0
FAR_DIST = 20.0
MAX_PAIRS_PER_CHAIN_PAIR = 100  # 防止大复合物产生过多对


def process_one_pdb(args):
    """处理单个 PDB 文件: 返回 (contact_pairs, far_pairs) 特征矩阵"""
    pdb_id, path = args
    try:
        chains_raw = defaultdict(lambda: defaultdict(list))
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
            chains_raw[chain][resseq].append((x,y,z,aa1))
        
        if len(chains_raw) < 2: return None
        
        # 每链残基列表
        chain_res = {}
        for chain, residues in chains_raw.items():
            res_list = []
            for resseq in sorted(residues):
                atoms = residues[resseq]
                centroid = np.mean([a[:3] for a in atoms], axis=0)
                aa1 = atoms[0][3]
                n_atoms = len(atoms)
                res_list.append((chain, resseq, centroid, aa1, n_atoms))
            if len(res_list) >= 3:
                chain_res[chain] = res_list
        
        if len(chain_res) < 2: return None
        
        # 构建残基级 KD 树
        trees = {}
        for chain, res_list in chain_res.items():
            pts = np.array([r[2] for r in res_list])
            trees[chain] = cKDTree(pts)
        
        # 跨链接触检测 + 特征提取
        contact_feats = []
        far_feats = []
        chain_ids = sorted(chain_res.keys())
        
        for i, ca in enumerate(chain_ids):
            for cb in chain_ids[i+1:]:
                ra = chain_res[ca]
                rb = chain_res[cb]
                ta = trees[ca]
                d, _ = ta.query(np.array([r[2] for r in rb]), k=1)
                
                contact_mask = d <= CONTACT_DIST
                far_mask = d > FAR_DIST
                
                # 接触残基对
                int_a_idx = np.where(contact_mask)[0]
                for ai in int_a_idx[:MAX_PAIRS_PER_CHAIN_PAIR]:
                    ra_feat = res_feat(ra[ai][3], ra[ai][4])
                    for bi in range(len(rb)):
                        if d[bi] <= CONTACT_DIST:
                            rb_feat = res_feat(rb[bi][3], rb[bi][4])
                            pair_f = pair_feat(ra_feat, rb_feat)
                            contact_feats.append(pair_f)
                            if len(contact_feats) >= MAX_PAIRS_PER_CHAIN_PAIR:
                                break
                    if len(contact_feats) >= MAX_PAIRS_PER_CHAIN_PAIR:
                        break
                
                # 远距残基对
                far_b_idx = np.where(far_mask)[0][:20]
                for bi in far_b_idx:
                    rb_feat = res_feat(rb[bi][3], rb[bi][4])
                    for ai in range(min(5, len(ra))):
                        ra_feat = res_feat(ra[ai][3], ra[ai][4])
                        pair_f = pair_feat(ra_feat, rb_feat)
                        far_feats.append(pair_f)
        
        if not contact_feats or not far_feats:
            return None
        
        return {
            'pdb_id': pdb_id,
            'contact': np.array(contact_feats[:200], dtype=np.float32),
            'far': np.array(far_feats[:200], dtype=np.float32),
        }
    except Exception as e:
        return None


def res_feat(aa1, n_atoms):
    """残基特征: AA 独热(20) + 原子数归一化(1) = 21 维"""
    onehot = [0.0] * 20
    if aa1 in AA_IDX: onehot[AA_IDX[aa1]] = 1.0
    return onehot + [min(1.0, n_atoms / 20.0)]


def pair_feat(ra_feat, rb_feat):
    """残基对特征: 拼接 + 差异 + 乘积 = 84 维"""
    diff = [ra_feat[i] - rb_feat[i] for i in range(len(ra_feat))]
    prod = [ra_feat[i] * rb_feat[i] for i in range(len(ra_feat))]
    return ra_feat + rb_feat + diff + prod


def main():
    t0 = time.time()
    
    # 收集文件列表
    pdb_files = []
    for f in sorted(os.listdir(PDB_WIDE)):
        if f.endswith('.pdb'):
            fp = os.path.join(PDB_WIDE, f)
            if os.path.getsize(fp) > 1000:  # 跳过空/残缺文件
                pdb_files.append((f.replace('.pdb',''), fp))
    print(f'待处理: {len(pdb_files)} PDB 文件', flush=True)

    # 并行处理
    from multiprocessing import Pool
    n_workers = min(8, os.cpu_count() or 4)
    all_contact, all_far, pdb_ids = [], [], []
    failed = 0
    
    with Pool(n_workers) as pool:
        for i, result in enumerate(pool.imap_unordered(process_one_pdb, pdb_files, chunksize=10)):
            if result is not None:
                all_contact.append(result['contact'])
                all_far.append(result['far'])
                pdb_ids.append(result['pdb_id'])
            else:
                failed += 1
            if (i + 1) % 200 == 0:
                elapsed = time.time() - t0
                print(f'  {i+1}/{len(pdb_files)} ({elapsed:.0f}s) ok={len(pdb_ids)} fail={failed}', flush=True)

    print(f'\n处理完成: ok={len(pdb_ids)} fail={failed} ({time.time()-t0:.0f}s)', flush=True)

    # 合并
    X_contact = np.vstack(all_contact)
    X_far = np.vstack(all_far)
    print(f'接触对: {X_contact.shape[0]} | 远距对: {X_far.shape[0]}', flush=True)

    # 标签 + 拼接
    rng = np.random.RandomState(SEED)
    n_pos_test = int(0.2 * X_contact.shape[0])
    n_neg_test = min(int(0.2 * X_far.shape[0]), n_pos_test)

    # 打乱
    perm_c = rng.permutation(X_contact.shape[0])
    perm_f = rng.permutation(X_far.shape[0])
    X_contact = X_contact[perm_c]
    X_far = X_far[perm_f]

    # 分 train/test
    X_train = np.vstack([X_contact[n_pos_test:], X_far[n_neg_test:n_neg_test + X_contact[n_pos_test:].shape[0]]])
    y_train = np.array([1] * X_contact[n_pos_test:].shape[0] + [0] * X_contact[n_pos_test:].shape[0])
    X_test = np.vstack([X_contact[:n_pos_test], X_far[:n_neg_test]])
    y_test = np.array([1] * n_pos_test + [0] * n_neg_test)

    # 打乱训练集
    perm = rng.permutation(X_train.shape[0])
    X_train, y_train = X_train[perm], y_train[perm]

    print(f'train: {X_train.shape} (pos={y_train.sum()}) | test: {X_test.shape} (pos={y_test.sum()})', flush=True)

    # 保存
    np.savez_compressed(OUT,
        X_train=X_train, y_train=y_train,
        X_test=X_test, y_test=y_test,
        pdb_ids=pdb_ids,
        feature_desc='AA onehot(20)+n_atoms(1) per residue, pair=concat+diff+prod (84 dim)',
    )
    print(f'written: {OUT} ({os.path.getsize(OUT)/1e6:.1f} MB)', flush=True)

    # 元数据
    meta = {
        'probe': 'PDB 广域扩样训练集',
        'date': '2026-12-01',
        'n_pdb_processed': len(pdb_ids), 'n_pdb_failed': failed,
        'n_contact_pairs': int(X_contact.shape[0]),
        'n_far_pairs': int(X_far.shape[0]),
        'n_train': len(X_train), 'n_test': len(X_test),
        'feature_dim': int(X_train.shape[1]),
        'contact_dist': CONTACT_DIST, 'far_dist': FAR_DIST,
    }
    json.dump(meta, open(os.path.join(BASE, 'pdb_wide_meta.json', ), 'w'), ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()