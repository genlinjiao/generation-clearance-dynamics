#!/usr/bin/env python3
"""J1 强形式: 独立正负集 (正=BAUMGART ChIP 峰, 负=未占据 PWM 匹配, 歧义=策展但无峰排除)
   + 逐 TF 浓度 (Taniguchi YFP 拷贝数)
判定: T1 占位率×浓度 Spearman (冻结预期 +)
     T2 占据位点中位亲和力×浓度 Spearman (解耦方向, 预期 −)
     T3 池化 AUROC: M_aff vs M_occ (Δ≥+0.05 → J1 强形式通过)
"""
import json, os, math, random, re
from collections import defaultdict, Counter
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

BASE = os.path.dirname(os.path.abspath(__file__))
THRESH_FRAC = 0.65
MIN_SITES = 10
SEED = 20261201
COMP_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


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


def build_pwm(cores):
    L = len(cores[0])
    pwm = np.zeros((4, L))
    for c in cores:
        for j, b in enumerate(c):
            if b in COMP_IDX:
                pwm[COMP_IDX[b], j] += 1
    return np.log2((pwm + 1.0) / (len(cores) * 0.25 + 1.0))


def scan(genome_int, pwm, thresh):
    L = pwm.shape[1]
    view = np.lib.stride_tricks.sliding_window_view(genome_int, L)
    scores = pwm[view, np.arange(L)].sum(axis=1)
    hits = np.where(scores >= thresh)[0]
    return list(zip(hits.tolist(), scores[hits].tolist()))


def revcomp_int(g):
    return np.array([3, 2, 1, 0])[g][::-1].copy()


def auroc(pos_scores, neg_scores):
    all_s = np.array(list(pos_scores) + list(neg_scores))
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
    peak_by_tf = defaultdict(list)
    for dsid, entry in peaks.items():
        tf = entry.get('tf')
        if tf:
            for row in entry['rows']:
                l, r = row.get('peakLeftPosition'), row.get('peakRightPosition')
                if l is not None and r is not None:
                    peak_by_tf[tf].append((l + r) // 2)
    peak_trees = {tf: cKDTree(np.array(v).reshape(-1, 1)) for tf, v in peak_by_tf.items() if len(v) >= 3}

    eligible = json.load(open(os.path.join(BASE, 'j1_strong_eligible.json')))['eligible']
    eligible_tfs = [e[0] for e in eligible]

    per_tf = {}
    pool_pos_aff, pool_pos_occ = [], []
    pool_neg_aff, pool_neg_occ = [], []
    rng.seed(SEED)

    for tf in eligible_tfs:
        sites = curated.get(tf, [])
        cores = [c for c, _, _ in sites]
        lengths = Counter(len(c) for c in cores)
        L, n = lengths.most_common(1)[0]
        cores_L = [c for c in cores if len(c) == L]
        conc = abund.get(tf.lower())
        if n < MIN_SITES or L < 6 or L > 40 or conc is None or tf not in peak_trees:
            per_tf[tf] = {'excluded': 'sites/conc/peaks 不足', 'n_sites_modal': n}
            continue
        pwm = build_pwm(cores_L)
        smax = pwm.sum(axis=0).max()
        thresh = THRESH_FRAC * smax
        fwd = scan(genome_int, pwm, thresh)
        rev = scan(revcomp_int(genome_int), pwm, thresh)
        rev_mapped = [(n_tot - pos - L, s) for (pos, s) in rev]
        allm = {}
        for pos, s in fwd + rev_mapped:
            if pos not in allm or s > allm[pos]:
                allm[pos] = s
        tree = peak_trees[tf]
        ltf = math.log(conc)
        cur_sites = sites
        occ_aff, unocc_aff = [], []
        for pos, s in sorted(allm.items()):
            d, _ = tree.query([pos], k=1)
            near_peak = float(np.atleast_1d(d)[0]) <= 200
            near_curated = any(cl - 100 <= pos <= cr + 100 for (c, cl, cr) in cur_sites)
            s01 = min(1.0, s / smax)
            so = s01 + ltf / 10.0
            if near_peak:
                occ_aff.append(s01)
                occ_occ = so
                pool_pos_aff.append(s01)
                pool_pos_occ.append(so)
            elif near_curated:
                pass  # 歧义: 策展但无峰, 排除
            else:
                unocc_aff.append(s01)
                pool_neg_aff.append(s01)
                pool_neg_occ.append(so)
        a_tf = auroc(occ_aff, unocc_aff) if occ_aff and unocc_aff else None
        rate = len(occ_aff) / len(allm) if allm else None
        per_tf[tf] = {'n_matches': len(allm), 'n_occupied': len(occ_aff),
                      'occupancy_rate': round(rate, 5) if rate is not None else None,
                      'auroc_within': round(a_tf, 3) if a_tf is not None else None,
                      'median_aff_occupied': round(float(np.median(occ_aff)), 3) if occ_aff else None,
                      'median_aff_unoccupied': round(float(np.median(unocc_aff)), 3) if unocc_aff else None,
                      'conc': conc, 'n_sites_modal': n}
        print(f'  {tf}: conc={conc} matches={len(allm)} occupied={len(occ_aff)} '
              f'rate={rate:.3f} auroc_within={per_tf[tf]["auroc_within"]}', flush=True)

    rows = [(tf, v['conc'], v['occupancy_rate'], v.get('auroc_within'),
             v.get('median_aff_occupied')) for tf, v in per_tf.items()
            if isinstance(v, dict) and v.get('occupancy_rate') is not None]
    t1, _ = spearmanr([np.log(r[1]) for r in rows], [r[2] for r in rows])
    t2_rows = [r for r in rows if r[4] is not None]
    t2, _ = spearmanr([np.log(r[1]) for r in t2_rows], [r[4] for r in t2_rows])
    a_aff = auroc(pool_pos_aff, pool_neg_aff)
    a_occ = auroc(pool_pos_occ, pool_neg_occ)
    delta = a_occ - a_aff
    verdict = ('T3 PASS (dAUROC>=+0.05)' if delta >= 0.05 else
               ('T3 边缘 (0<d<0.05)' if delta > 0 else 'T3 证伪 (d<=0)'))
    result = {
        'probe': 'J1 强形式: 独立正负集 (ChIP 峰 vs 未占据匹配) + 逐 TF 浓度',
        'date': '2026-12-01',
        'n_tf': len([r for r in rows]), 'n_pos_pool': len(pool_pos_aff),
        'n_neg_pool': len(pool_neg_aff),
        'T1_occupancy_rate_vs_lnTF': {'rho': round(float(t1), 3), 'n': len(rows),
                                      'expected': 'positive (框架: 浓度钉住占位率)'},
        'T2_occupied_median_affinity_vs_lnTF': {'rho': round(float(t2), 3), 'n': len(t2_rows),
                                                'expected': 'negative (亲和力-占位解耦方向)'},
        'T3_pooled': {'auroc_affinity': round(a_aff, 4), 'auroc_occupancy': round(a_occ, 4),
                      'delta': round(delta, 4), 'verdict': verdict},
        'per_tf': {tf: v for tf, v in per_tf.items() if isinstance(v, dict)},
        'note': '正集=ChIP 峰 ±200bp (独立于 RegulonDB 策展); 歧义=策展但无峰的匹配排除; '
                '负集=既无峰又非策展的 PWM 匹配 (≥65% 阈值); 浓度=Taniguchi YFP 拷贝数'
    }
    fp = os.path.join(BASE, 'j1_strong_result.json')
    json.dump(result, open(fp, 'w'), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in result.items() if k != 'per_tf'},
                     ensure_ascii=False, indent=1))
    print('written:', fp)


if __name__ == '__main__':
    main()
