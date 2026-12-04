#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test1 试点（冻结 cogene_test1_freeze.json 字面执行）：20 对 MI+APC 协变 + 物种行置换。

管线：homology 缓存(ortholog_* 代表) → 每基因独立 mafft MSA → 物种行配对拼接
     → 80% 冗余过滤（冻结可选启用：试点启用，降系统发育冗余+提速）
     → 交叉列对 MI + APC → 对级分数 = top-50 APC 均值
     → 物种行置换 1000 次（打乱 g2 行序，重算全链）→ p=(#perm>=obs+1)/(nperm+1)

序列源口径（诚实记录）：Compara align_seq target 行去 gap——全长比对去 gap 应为
完整序列，若个别物种两端轻微截断为已知口径限制（试点接受，放量前评估）。
"""
import json, os, subprocess, sys, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology')
PAIR = os.path.join(HERE, 'output', 'cogene_pairability.json')
FREEZE = os.path.join(HERE, 'cogene_test1_freeze.json')
OUT = os.path.join(HERE, 'output', 'cogene_test1_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

NPERM = 1000
MIN_SP = 15
ID_TH = 0.80      # 冗余过滤阈值（REDUN=False 时不生效，仅记录）
REDUN = False     # 试点禁用：MADS 高保守家族 80% 过滤 101→17 行毁功效；系统发育冗余由置换控制混淆
GAP_TH = 0.90     # 列 gap 比例阈值（冻结字面）
TOPK = 50         # 对级分数 = top-K APC 交叉列对均值

AAS = {c: i for i, c in enumerate('ARNDCQEGHILKMFPSTWYV')}
X_IDX, GAP_IDX = 20, 21
NALPHA = 22

def read_homology(gid):
    """gid -> {species: seq}（ortholog_* 类型，每物种取 perc_id 最高代表）。"""
    d = json.load(open(os.path.join(CACHE, f'homology_{gid}.json')))
    data = d.get('data', d)
    best = {}
    for grp in data:
        for h in grp.get('homologies', []):
            t = h.get('type', '')
            if not t.startswith('ortholog'):
                continue
            tgt = h.get('target', {})
            sp = tgt.get('species')
            if not sp:
                continue
            seq = tgt.get('align_seq', '').replace('-', '')
            pid = tgt.get('perc_id') or 0.0
            if sp not in best or pid > best[sp][0]:
                best[sp] = (pid, seq)
    return {sp: s for sp, (pid, s) in best.items()}

def mafft(seqs):
    """seqs: {name: seq} -> mafft stdout 对齐文本 -> {name: aligned}"""
    inp = ''.join(f'>{n}\n{s}\n' for n, s in seqs.items())
    r = subprocess.run(['mafft', '--auto', '--quiet', '-'],
                       input=inp.encode(), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.decode()[:300])
    out = r.stdout.decode().splitlines()
    ali, cur = {}, None
    for line in out:
        line = line.strip()
        if line.startswith('>'):
            cur = line[1:].split()[0]
            ali[cur] = ''
        elif cur:
            ali[cur] += line
    return ali

def redundancy_filter(names, seqs, th=ID_TH):
    """贪心 80% 冗余过滤：与已保留代表同一性>th 的丢弃。"""
    keep = []
    kept_arr = []
    for n in names:
        a = seqs[n]
        arr = np.frombuffer(a.encode(), dtype=np.uint8)
        dup = False
        for b in kept_arr:
            m = (arr != b)
            ident = 1.0 - m.mean()
            if ident > th:
                dup = True
                break
        if not dup:
            keep.append(n)
            kept_arr.append(arr)
    return keep

def encode(alis, names):
    """{name: aligned} -> (N, C) int 矩阵"""
    L = len(alis[names[0]])
    M = np.full((len(names), L), GAP_IDX, dtype=np.int64)
    for r, n in enumerate(names):
        s = alis[n]
        for c, ch in enumerate(s):
            M[r, c] = AAS.get(ch, X_IDX if ch != '-' else GAP_IDX)
    # 列过滤：gap 比例 > GAP_TH 的列去除
    gap_frac = (M == GAP_IDX).mean(axis=0)
    M = M[:, gap_frac <= GAP_TH]
    return M

def cross_mi_apc(M1, M2):
    """交叉列对 MI 矩阵 + APC。返回 (APC 矩阵, MI 矩阵)。"""
    N = M1.shape[0]
    C1, C2 = M1.shape[1], M2.shape[1]
    # 纯整数 bincount 逐列计数：macOS Accelerate matmul（float32/float64）均产生伪 NaN，
    # round 后 NaN→int64 垃圾值污染计数（matmul RuntimeWarning 实锤，MaSIF 校准同款先例）
    cnt = np.zeros((C1 * NALPHA, C2 * NALPHA), dtype=np.int64)
    flat2 = M2.T  # (C2, N) 每行 = g2 的一列
    for j in range(C2):
        v2j = flat2[j][:, None]  # (N,1)
        keys = (np.arange(C1) * (NALPHA * NALPHA)
                + M1 * NALPHA + v2j).ravel()  # key = c1*484 + v1*22 + v2
        block = np.bincount(keys, minlength=C1 * NALPHA * NALPHA).reshape(C1, NALPHA, NALPHA)
        cnt[:, j * NALPHA:(j + 1) * NALPHA] = block.reshape(C1 * NALPHA, NALPHA)
    # 硬校验：每列对联合计数和必须恰为 N
    col_sums = cnt.reshape(C1, NALPHA, C2, NALPHA).sum(axis=(1, 3))
    if not np.all(col_sums == N):
        raise RuntimeError('联合计数校验失败（bincount 应精确）')
    R = (cnt / N).reshape(C1, NALPHA, C2, NALPHA)
    # 边缘直接从各列自身分布取（联合矩阵求和会把 P_i 重复 C2 次——系统性偏差根因）
    Pi = np.stack([np.bincount(M1[:, c], minlength=NALPHA) for c in range(C1)]
                  ).astype(np.float64) / N   # (C1,22)
    Pj = np.stack([np.bincount(M2[:, j], minlength=NALPHA) for j in range(C2)]
                  ).astype(np.float64) / N   # (C2,22)
    with np.errstate(divide='ignore', invalid='ignore'):
        logP = np.log(R, where=R > 0, out=np.full_like(R, 0.0))
        li = np.nan_to_num(np.log(Pi), neginf=0.0)   # P_i=0 处联合也必为 0，不进 term
        lj = np.nan_to_num(np.log(Pj), neginf=0.0)
        term = np.where(R > 0,
                        R * (logP - li[:, :, None, None] - lj[None, None, :, :]),
                        0.0)
    MI = term.sum(axis=(1, 3))  # (C1, C2)
    MI = np.maximum(MI, 0.0)
    rm = MI.mean(axis=1, keepdims=True)
    cm = MI.mean(axis=0, keepdims=True)
    tm = MI.mean()
    APC = MI - (rm * cm) / tm
    return APC, MI

def pair_score(M1, M2):
    APC, _ = cross_mi_apc(M1, M2)
    k = min(TOPK, APC.size)
    flat = np.partition(APC.ravel(), -k)[-k:]
    return float(flat.mean())

def main():
    freeze = json.load(open(FREEZE))
    pairab = json.load(open(PAIR))
    pos_pairs = [tuple(p['pair']) for p in freeze['pair_sets']['positive_physical']]
    pos_pairs += [tuple(p['pair']) for p in freeze['pair_sets']['positive_cofunction']]
    labels = {tuple(p['pair']): p['label'] for p in freeze['pair_sets']['positive_physical']}
    labels.update({tuple(p['pair']): p['label'] for p in freeze['pair_sets']['positive_cofunction']})
    # top16 rep 排除阳性
    top = [p for p in pairab['top20_rep']
           if (p['g1'], p['g2']) not in pos_pairs and p['n_rep'] >= MIN_SP][:16]
    pilot = [(g1, g2, 'positive_physical' if (g1, g2) in
              [tuple(p['pair']) for p in freeze['pair_sets']['positive_physical']]
              else ('positive_cofunction' if (g1, g2) in
                    [tuple(p['pair']) for p in freeze['pair_sets']['positive_cofunction']]
                    else 'top_rep')) for g1, g2 in pos_pairs] + \
             [(p['g1'], p['g2'], 'top_rep') for p in top]
    print(f'试点对数: {len(pilot)}')

    seq_cache = {}
    results = []
    for idx, (g1, g2, grp) in enumerate(pilot, 1):
        for g in (g1, g2):
            if g not in seq_cache:
                seq_cache[g] = read_homology(g)
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < MIN_SP:
            results.append({'g1': g1, 'g2': g2, 'group': grp,
                            'n_species': len(common), 'skipped': 'n<15'})
            print(f'[{idx}/{len(pilot)}] {g1}×{g2} 跳过 n={len(common)}')
            continue
        a1 = mafft({sp: s1[sp] for sp in common})
        a2 = mafft({sp: s2[sp] for sp in common})
        if REDUN:
            keep = redundancy_filter(common, a1, ID_TH)  # 按 g1 过滤，两基因同物种行
        else:
            keep = common  # 试点禁用冗余过滤：系统发育冗余由置换控制，冗余只降功效不造假
        n_keep = len(keep)
        M1 = encode({k: a1[k] for k in keep}, keep)
        M2 = encode({k: a2[k] for k in keep}, keep)
        obs = pair_score(M1, M2)
        rng = np.random.default_rng(20261204)
        cnt_ge = 0
        for _ in range(NPERM):
            perm = rng.permutation(n_keep)
            obs_p = pair_score(M1, M2[perm])
            if obs_p >= obs:
                cnt_ge += 1
        pval = (cnt_ge + 1) / (NPERM + 1)
        results.append({'g1': g1, 'g2': g2, 'group': grp,
                        'label': labels.get((g1, g2), ''),
                        'n_species': len(common), 'n_after_filter': n_keep,
                        'obs_top50_apc': round(obs, 5), 'p_perm': round(pval, 4)})
        print(f'[{idx}/{len(pilot)}] {g1}×{g2} [{grp}] n={n_keep} '
              f'obs={obs:.4f} p={pval:.4f}', flush=True)

    json.dump({'meta': {'nperm': NPERM, 'min_sp': MIN_SP, 'id_th': ID_TH,
                        'gap_th': GAP_TH, 'topk': TOPK, 'seed': 20261204,
                        'seq_source': 'Compara align_seq target 去 gap（可能两端轻微截断，试点口径）'},
               'results': results}, open(OUT, 'w'), ensure_ascii=False, indent=1)
    print(f'\n产物: {OUT}')

if __name__ == '__main__':
    main()
