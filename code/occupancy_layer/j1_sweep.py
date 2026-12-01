#!/usr/bin/env python3
"""J1 改进轮: 阈值扫描 (65-85%) × 双打分模式 (log-odds / IC 加权) 对比
单次扫描多阈值切片复用; 判定同 j1_strong.py (T1/T2/T3)"""
import json, os, math, random, re
from collections import defaultdict, Counter
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

BASE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261201
MIN_SITES = 10
COMP_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
THRESHOLDS = [0.65, 0.70, 0.75, 0.80, 0.85]
MODES = ['logodds', 'ic_weighted']


def core_seq(seq):
    m = re.findall(r'[A-Z]{4,}', seq or '')
    return max(m, key=len) if m else None


def load_curated():
    out = defaultdict(list)
    for line in open(os.path.join(BASE, 'TF-RISet.txt'), encoding='utf-8'):
        if line.startswith('1)id'):
            continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 11:
            continue
        tf = parts[3]
        try:
            left, right = int(parts[6]), int(parts[7])
        except ValueError:
            continue
        c = core_seq(parts[9])
        if c:
            out[tf].append((c, left, right))
    return out


def load_abundance():
    d = json.load(open(os.path.join(BASE, 'paxdb_taniguchi.json')))
    return {x['preferred_name'].lower(): x['abundance'] for x in d if x.get('preferred_name')}


def load_genome():
    return ''.join(l for l in open(os.path.join(BASE, 'NC_000913.3.fasta'))
                   if not l.startswith('>')).strip().upper()


def build_pwms(cores):
    """双模式 PWM: log-odds 与 IC 加权 (IC_j × log-odds)"""
    L = len(cores[0])
    cnt = np.zeros((4, L))
    for c in cores:
        for j, b in enumerate(c):
            if b in COMP_IDX:
                cnt[COMP_IDX[b], j] += 1
    f = (cnt + 1.0) / (cnt.sum(axis=0) + 4.0)
    logodds = np.log2(f / 0.25)
    ic = np.sum(f * np.log2(f / 0.25), axis=0)  # 每列信息含量 (bits)
    ic_w = ic[None, :] * logodds
    return {'logodds': logodds, 'ic_weighted': ic_w}


def scan_scores(genome_int, pwm, rev_int):
    L = pwm.shape[1]
    out = []
    for gi in (genome_int, rev_int):
        n = len(gi) - L + 1
        view = np.lib.stride_tricks.sliding_window_view(gi, L)
        s = pwm[view, np.arange(L)].sum(axis=1)
        out.append(s)
    return out


def revcomp_int(g):
    return np.array([3, 2, 1, 0])[g][::-1].copy()


def auroc(pos_scores, neg_scores):
    all_s = np.array(list(pos_scores) + list(neg_scores))
    if len(all_s) == 0:
        return None
    order = np.argsort(all_s, kind='mergesort')
    ranks = np.empty(len(all_s))
    ranks[order] = np.arange(1, len(all_s) + 1)
    sorted_s = all_s[order]
    i = 0
    while i < len(sorted_s):
        j = i
        while j + 1 < len(sorted_s) and sorted_s[j + 1] == sorted_s[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + 1 + j + 1) / 2.0
        i = j + 1
    n_pos = len(pos_scores)
    rp = ranks[:n_pos]
    return (rp.sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * len(neg_scores))


def main():
    rng = random.Random(SEED)
    curated = load_curated()
    abund = load_abundance()
    genome = load_genome()
    genome_int = np.array([COMP_IDX.get(b, 0) for b in genome])
    rc_int = revcomp_int(genome_int)
    n_tot = len(genome)

    peaks = json.load(open(os.path.join(BASE, 'peaks_full_raw.json')))
    eligible = json.load(open(os.path.join(BASE, 'j1_strong_eligible.json')))['eligible']
    eligible_tfs = [e[0] for e in eligible]

    peak_by_tf = defaultdict(list)
    for dsid, entry in peaks.items():
        t = entry.get('tf')
        if t:
            for row in entry['rows']:
                l, r = row.get('peakLeftPosition'), row.get('peakRightPosition')
                if l is not None and r is not None:
                    peak_by_tf[t].append((l + r) // 2)

    results = {}  # (mode, thresh) -> {...}
    pool = {k: {'pos_aff': [], 'pos_occ': [], 'neg_aff': [], 'neg_occ': []}
            for k in [(m, t) for m in MODES for t in THRESHOLDS]}
    for tf in eligible_tfs:
        sites = curated.get(tf, [])
        cores = [c for c, _, _ in sites]
        lengths = Counter(len(c) for c in cores)
        L, n = lengths.most_common(1)[0]
        cores_L = [c for c in cores if len(c) == L]
        conc = abund.get(tf.lower())
        if n < MIN_SITES or L < 6 or L > 40 or conc is None:
            continue
        peak_rows = peak_by_tf.get(tf, [])
        if len(peak_rows) < 3:
            print(f'  {tf}: skip (peaks<3)', flush=True)
            continue
        pwms = build_pwms(cores_L)
        smax_logodds = pwms['logodds'].sum(axis=0).max()
        cur_sites = sites
        tree = cKDTree(np.array(peak_rows).reshape(-1, 1))
        ltf = math.log(conc)
        for mode in MODES:
            pwm = pwms[mode]
            mmax = pwm.sum(axis=0).max()
            scores_fwd, scores_rev = scan_scores(genome_int, pwm, rc_int)
            rev_mapped_scores = scores_rev[::-1]
            # 合并双链: 正链位置 pos 与 rev 对应位置 n_tot-L-pos
            n_win = len(scores_fwd)
            best = np.maximum(scores_fwd, rev_mapped_scores)
            hit_idx = np.where(best >= THRESHOLDS[0] * mmax)[0]
            if len(hit_idx) == 0:
                continue
            # 一次性标注: KD 树批量查询
            q = np.array([[hit_idx[k] + L // 2] for k in range(len(hit_idx))])
            dists, _ = tree.query(q, k=1)
            occ_mask = dists.flatten() <= 200
            # 策展邻近 (歧义排除)
            cur_mids = [(cl + cr) // 2 for (c, cl, cr) in cur_sites]
            ct = cKDTree(np.array(cur_mids).reshape(-1, 1))
            dc, _ = ct.query(q, k=1)
            amb_mask = dc.flatten() <= 100
            for thresh in THRESHOLDS:
                keep = best[hit_idx] >= thresh * mmax
                hi = hit_idx[keep]
                om = occ_mask[keep]
                am = amb_mask[keep]
                scores_kept = best[hi][om]
                pos_scores = scores_kept / mmax
                neg_mask = (~om) & (~am)
                neg_scores = best[hi][neg_mask] / mmax
                if len(pos_scores) == 0 or len(neg_scores) == 0:
                    continue
                n_neg_sample = min(len(neg_scores), 200000)
                sel = rng.sample(range(len(neg_scores)), n_neg_sample)
                neg_scores_s = [neg_scores[i] for i in sel]
                a_aff = auroc(pos_scores, neg_scores_s)
                pos_occ = pos_scores + ltf / 10.0
                neg_occ = [n + ltf / 10.0 for n in neg_scores_s]
                a_occ = auroc(pos_occ, neg_occ)
                key = (mode, thresh)
                results.setdefault(key, {'n_pos': 0, 'n_neg': 0, 'n_tf': 0, 'tf': []})
                results[key]['n_pos'] += len(pos_scores)
                results[key]['n_neg'] += n_neg_sample
                results[key]['n_tf'] += 1
                results[key]['tf'].append({'tf': tf, 'n_pos': len(pos_scores),
                                           'n_neg': n_neg_sample,
                                           'auroc_aff': round(a_aff, 3),
                                           'auroc_occ': round(a_occ, 3)})
                pl = pool[key]
                pl['pos_aff'].extend(pos_scores)
                pl['pos_occ'].extend(pos_occ)
                pl['neg_aff'].extend(neg_scores[i] for i in sel)
                pl['neg_occ'].extend(neg_occ)
        print(f'{tf} done', flush=True)

    # 汇总: 逐格池化 AUROC
    table = []
    for (mode, thresh), v in sorted(results.items(), key=lambda x: (x[0][1], x[0][0])):
        pl = pool[(mode, thresh)]
        a_aff = auroc(pl['pos_aff'], pl['neg_aff'])
        a_occ = auroc(pl['pos_occ'], pl['neg_occ'])
        row = {'mode': mode, 'thresh': thresh, 'n_tf': v['n_tf'],
               'n_pos': v['n_pos'], 'n_neg_sampled': v['n_neg'],
               'auroc_aff': round(a_aff, 4), 'auroc_occ': round(a_occ, 4),
               'delta': round(a_occ - a_aff, 4)}
        table.append(row)
        print(f"{mode:12s} thr={thresh:.2f} nTF={v['n_tf']} "
              f"aff={row['auroc_aff']:.4f} occ={row['auroc_occ']:.4f} "
              f"delta={row['delta']:+.4f}", flush=True)
    json.dump({'table': table, 'details': {f'{m}_{t}': v for (m, t), v in results.items()}},
              open(os.path.join(BASE, 'j1_sweep_result.json'), 'w'),
              ensure_ascii=False, indent=1)
    print('saved: j1_sweep_result.json', flush=True)


if __name__ == '__main__':
    main()
