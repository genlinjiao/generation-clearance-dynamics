#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""j1_heldout_check.py — 扩样面板循环性消除检验 (预注册式: 判据先于运行)

背景: r3 评审指出扩样面板 PWM 由 curated 位点构建, 正集也是同一批位点
(training-on-test 循环)。本检验把每 TF 的模态长度 curated 位点按基因组
位置排序后奇偶二分: A 半建 PWM, B 半作正集 (±200bp), 重算 T1
(occupancy_rate × ln[TF] Spearman) 与逐 TF within-TF AUROC。

判据 (冻结于运行前):
  H1: held-out T1 rho 仍 > 0 且 p < 0.05  → 浓度关联非循环伪影
  H2: held-out T1 rho ≤ 0 或 p ≥ 0.05     → 循环伪影主导, 面板降格
  附: 逐 TF AUROC(held-out) 中位数 vs 原版 (预期原版因 self-match 偏高)
"""
import os, sys, json, math, random, bisect
from collections import defaultdict, Counter
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from j1_occupancy_vs_affinity import (load_curated, load_abundance, load_genome,
                                      build_pwm, revcomp_int, COMP_IDX,
                                      THRESH_FRAC, WIN, SEED)

def scan(genome_int, pwm, thresh):
    """数值等价于原版 fancy-indexing scan (求和顺序差异 ~1e-15, C 层卷积速度)."""
    L = pwm.shape[1]
    n = len(genome_int) - L + 1
    if n <= 0:
        return []
    oh = np.zeros((4, len(genome_int)), dtype=np.float64)
    oh[genome_int, np.arange(len(genome_int))] = 1.0
    scores = np.zeros(n, dtype=np.float64)
    for k in range(4):
        scores += np.convolve(oh[k], pwm[k][::-1], mode='valid')
    hits = np.where(scores >= thresh)[0]
    return list(zip(hits.tolist(), scores[hits].tolist()))


def auroc(pos, neg):
    """U/(P*N) via average ranks (numpy, O((P+N)log(P+N)); ties → average rank,
    equivalent to the Mann-Whitney U with 0.5 credit for ties)."""
    if not pos or not neg:
        return None
    all_v = np.array(pos + neg, dtype=np.float64)
    n = len(all_v)
    order = np.argsort(all_v, kind='mergesort')
    sv = all_v[order]
    r = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and sv[j + 1] == sv[i]:
            j += 1
        r[i:j + 1] = (i + j + 2) / 2.0
        i = j + 1
    ranks = np.empty(n, dtype=np.float64)
    ranks[order] = r
    n1 = len(pos)
    rp = ranks[:n1].sum()
    return (rp - n1 * (n1 + 1) / 2.0) / (n1 * (n - n1))

def spearman(x, y):
    n = len(x)
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    rx -= rx.mean(); ry -= ry.mean()
    denom = math.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    if denom == 0:
        return None
    return float((rx * ry).sum() / denom)

def perm_p(x, y, obs, n_perm=10000, seed=20261208):
    rng = random.Random(seed)
    ge = 0
    y2 = list(y)
    for _ in range(n_perm):
        rng.shuffle(y2)
        r = spearman(x, y2)
        if r is not None and r >= obs:
            ge += 1
    return (ge + 1) / (n_perm + 1)

def main():
    curated = load_curated()
    counts = load_abundance('integrated')
    genome = load_genome()
    genome_int = np.array([COMP_IDX.get(b, 0) for b in genome])
    rc_int = revcomp_int(genome_int)

    # 构建面板: 与原版同门 (浓度 + 模态长度位点数 >= MIN_SITES)
    MIN_SITES = 10
    tf_pwms = {}
    excluded = Counter()
    for tf, sites in curated.items():
        conc = counts.get(tf.lower())
        cores = [c for c, _, _ in sites]
        lengths = Counter(len(c) for c in cores)
        L, n = lengths.most_common(1)[0]
        cores_L = [c for c in cores if len(c) == L]
        coords_L = [(cl, cr) for (c, cl, cr) in sites if len(c) == L]
        if conc is None:
            excluded['无浓度数据'] += 1; continue
        if n < MIN_SITES or L < 6 or L > 40:
            excluded['位点不足或长度异常'] += 1; continue
        tf_pwms[tf] = {'cores_L': cores_L, 'coords_L': coords_L, 'conc': conc, 'L': L}
    print(f'入组 TF: {len(tf_pwms)} | 排除: {dict(excluded)}', flush=True)

    per_tf = {}
    for tf in sorted(tf_pwms):
        info = tf_pwms[tf]
        coords = sorted(info['coords_L'])          # 按位置排序
        build_set = coords[0::2]                    # A 半建 PWM
        test_set = coords[1::2]                     # B 半作正集
        cores_build = [curated_cores_cache(tf, info, i) for i in range(0)]  # placeholder
        # 从 curated 原始位点取 build 半的序列
        # 重建 cores 与坐标的对应: load_curated 返回 (core, left, right)
        # 此处直接从 curated 重取
        sites_full = curated[tf]
        L = info['L']
        pairs = [(c, cl, cr) for (c, cl, cr) in sites_full if len(c) == L]
        pairs_sorted = sorted(pairs, key=lambda t: (t[1], t[2]))
        build_pairs = pairs_sorted[0::2]
        test_pairs = pairs_sorted[1::2]
        cores_build = [c for c, _, _ in build_pairs]
        pwm = build_pwm(cores_build)
        smax = pwm.sum(axis=0).max()
        thresh = THRESH_FRAC * smax
        fwd = scan(genome_int, pwm, thresh)
        rev = scan(rc_int, pwm, thresh)
        n_tot = len(genome)
        rev_mapped = [(n_tot - pos - L, s) for (pos, s) in rev]
        allm = {}
        for pos, s in fwd + rev_mapped:
            if pos not in allm or s > allm[pos]:
                allm[pos] = s
        s01_all = {pos: min(1.0, s / smax) for pos, s in allm.items()}
        ltf = math.log(info['conc'])
        # 合并 test 区间后 bisect 判定 (O(log m) per match)
        ivs = sorted((cl - WIN, cr + WIN) for (_, cl, cr) in test_pairs)
        merged_iv = []
        for a, b in ivs:
            if merged_iv and a <= merged_iv[-1][1]:
                if b > merged_iv[-1][1]:
                    merged_iv[-1][1] = b
            else:
                merged_iv.append([a, b])
        starts = [m[0] for m in merged_iv]
        pos_s, neg_s = [], []
        n_pos = 0
        for pos in sorted(s01_all):
            s01 = s01_all[pos]
            i = bisect.bisect_right(starts, pos) - 1
            occ = i >= 0 and pos <= merged_iv[i][1]
            if occ:
                pos_s.append(s01); n_pos += 1
            else:
                neg_s.append(s01)
        a_tf = auroc(pos_s, neg_s) if pos_s and neg_s else None
        per_tf[tf] = {'n_matches': len(allm), 'n_pos': n_pos, 'conc': info['conc'],
                      'auroc_within': a_tf,
                      'rate': n_pos / len(allm) if allm else None}
        print(f'  {tf}: conc={info["conc"]} matches={len(allm)} pos={n_pos} '
              f'rate={per_tf[tf]["rate"]:.4f} auroc={a_tf if a_tf is None else round(a_tf,3)}', flush=True)

    tfs = [t for t in per_tf if per_tf[t]['rate'] is not None]
    x = [math.log(per_tf[t]['conc']) for t in tfs]
    y_rate = [per_tf[t]['rate'] for t in tfs]
    rho_rate = spearman(x, y_rate)
    p_rate = perm_p(x, y_rate, rho_rate)
    aurocs = [per_tf[t]['auroc_within'] for t in tfs if per_tf[t]['auroc_within'] is not None]
    out = {
        'probe': 'J1 扩样面板循环性消除检验 (held-out 位点二分: A 半建 PWM / B 半正集)',
        'date': '2026-12-09',
        'freeze': {'H1': 'held-out T1 rho>0 且 p<0.05 → 非循环伪影',
                   'H2': '否则 → 循环伪影主导, 面板降格',
                   'split': '模态长度位点按 (left,right) 排序后奇偶二分',
                   'pre_registered_before_analysis': True},
        'n_tf': len(tfs),
        'T1_heldout': {'rho': round(rho_rate, 4), 'p': round(p_rate, 5), 'n': len(tfs)},
        'auroc_heldout_median': round(float(np.median(aurocs)), 4) if aurocs else None,
        'auroc_heldout_n': len(aurocs),
        'per_tf': {t: {k: (round(v, 5) if isinstance(v, float) else v)
                       for k, v in per_tf[t].items()} for t in tfs},
    }
    verdict = 'H1 PASS (浓度关联非循环伪影)' if (rho_rate > 0 and p_rate < 0.05) else 'H2 (循环/功效不足, 面板降格)'
    out['verdict'] = verdict
    fn = os.path.join(BASE, 'j1_heldout_result.json')
    json.dump(out, open(fn, 'w'), ensure_ascii=False, indent=1)
    print('== verdict:', verdict)
    print('== T1 held-out: rho=%.4f p=%.5f n=%d' % (rho_rate, p_rate, len(tfs)))
    print('== AUROC held-out median:', out['auroc_heldout_median'])
    print('== saved:', fn)

def curated_cores_cache(*a):
    return None

if __name__ == '__main__':
    main()
