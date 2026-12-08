#!/usr/bin/env python3
"""J1 跨物种对照: S. cerevisiae 强形式 (与 E.coli j1_strong.py 同口径)
正集 = UCSC transRegCode (Harbison 2004 ChIP-chip) 峰 ±200bp
负集 = 无峰的 JASPAR PWM 匹配 (>=65% SMAX)
浓度 = pax-db v6.1 integrated ppm (gene_name)
读数: T1 occupancy×lnTF rho / T2 occ-aff×lnTF rho / T3 池化 AUROC(M_occ vs M_aff)
冻结: yeast_freeze.json (预注册先于分析)
"""
import json, os, math, re, glob
from collections import defaultdict
import numpy as np
from scipy.stats import spearmanr

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # occupancy_data/
YEAST = os.path.dirname(os.path.abspath(__file__))  # occupancy_data/yeast/
OD = os.path.dirname(BASE)
THRESH_FRAC = 0.65
MIN_PEAKS = 3
COMP_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


def load_genome():
    txt = []
    for tf in sorted(glob.glob(os.path.join(YEAST, 'genome/chromFa/*.fa'))):
        txt += [l.strip() for l in open(tf) if not l.startswith('>')]
    return ''.join(txt).upper()


def load_abundance():
    conc = {}
    for l in open(os.path.join(YEAST, 'abundance/4932-WHOLE_ORGANISM-integrated-v6.1.txt')):
        if l.startswith('#') or not l.strip():
            continue
        p = l.rstrip('\n').split('\t')
        if len(p) >= 3:
            conc[p[0].upper()] = float(p[2])
    return conc


def load_peaks():
    peaks = defaultdict(list)
    for f in sorted(glob.glob(os.path.join(YEAST, 'chip/ucsc_transRegCode_*.json'))):
        try:
            d = json.load(open(f))
            for it in (d.get('transRegCode', []) if isinstance(d.get('transRegCode'), list) else []):
                peaks[it['name'].upper()].append((it['chromStart'] + it['chromEnd']) // 2)
        except Exception:
            pass
    return peaks


def load_pwm(name, pwm_dir):
    """JASPAR PFM: 4 行 (A/C/G/T) x L 列 (位点)."""
    p = os.path.join(pwm_dir, name + '.pfm')
    if not os.path.exists(p):
        return None
    nums = []
    for line in open(p):
        line = line.strip()
        if line.startswith('>') or not line:
            continue
        parts = line.split()
        if len(parts) >= 4:
            nums.append([float(x) for x in parts])  # 全列 (JASPAR PFM 行=碱基, 列=位点)
    if len(nums) != 4:
        return None  # JASPAR PFM 恰 4 行
    L = len(nums[0])
    if L < 6 or L > 40:
        return None
    pwm = np.array([[nums[b][j] for b in range(4)] for j in range(L)])  # L x 4
    return np.log2((pwm + 1.0) / (pwm.sum(axis=1, keepdims=True) + 1.0))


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
    n_pos = len(pos_scores)
    rp = ranks[:n_pos]
    return (rp.sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * len(neg_scores))


def main():
    peaks = load_peaks()
    abund = load_abundance()
    genome = load_genome()
    genome_int = np.array([COMP_IDX.get(b, 0) for b in genome])
    rc_int = revcomp_int(genome_int)
    n_tot = len(genome)
    print(f"genome {n_tot} bp, TF peaks {len(peaks)}, abundance {len(abund)}", flush=True)

    pwm_dir = os.path.join(YEAST, 'pwm')
    name_map = json.load(open(os.path.join(pwm_dir, 'name_to_pfm.json')))
    qual = json.load(open(os.path.join(YEAST, 'qualified_tfs.json')))['qualified_tfs']

    per_tf = {}
    pool_pos_aff, pool_pos_occ, pool_neg_aff, pool_neg_occ = [], [], [], []
    for tf in qual:
        pwm = load_pwm(tf, pwm_dir)
        if pwm is None:
            pth = name_map.get(tf)
            if pth:
                pwm = load_pwm(os.path.basename(pth).replace('.pfm', ''), pwm_dir)
        if pwm is None:
            per_tf[tf] = {'excluded': 'no PFM'}
            continue
        pm_name = next((r['matrix_id'] for r in
                        json.load(open(os.path.join(pwm_dir, 'jaspar_fungi_meta.json')))['results'] +
                        json.load(open(os.path.join(pwm_dir, 'jaspar_fungi_meta_p2.json')))['results']
                        if r['name'] == tf), None)
        conc = abund.get(tf.upper())
        pl = peaks.get(tf.upper(), [])
        if conc is None or len(pl) < MIN_PEAKS:
            per_tf[tf] = {'excluded': 'conc/peaks'}
            continue
        smax = pwm.sum(axis=0).max()
        thresh = THRESH_FRAC * smax
        fwd = scan(genome_int, pwm, thresh)
        rev = scan(rc_int, pwm, thresh)
        rev_mapped = [(n_tot - pos - pwm.shape[1], s) for (pos, s) in rev]
        allm = {}
        for pos, s in fwd + rev_mapped:
            if pos not in allm or s > allm[pos]:
                allm[pos] = s
        peak_arr = np.array(pl).reshape(-1, 1)
        from scipy.spatial import cKDTree
        tree = cKDTree(peak_arr)
        ltf = math.log(conc)
        occ_aff, unocc_aff = [], []
        for pos, s in sorted(allm.items()):
            d, _ = tree.query([pos], k=1)
            near = float(np.atleast_1d(d)[0]) <= 200
            s01 = min(1.0, s / smax)
            if near:
                occ_aff.append(s01)
                pool_pos_aff.append(s01)
                pool_pos_occ.append(s01 + ltf / 10.0)
            else:
                unocc_aff.append(s01)
                pool_neg_aff.append(s01)
                pool_neg_occ.append(s01 + ltf / 10.0)
        rate = len(occ_aff) / len(allm) if allm else None
        a_tf = auroc(occ_aff, unocc_aff) if occ_aff and unocc_aff else None
        per_tf[tf] = {'n_matches': len(allm), 'n_occupied': len(occ_aff),
                      'occupancy_rate': round(rate, 5) if rate is not None else None,
                      'auroc_within': round(a_tf, 3) if a_tf is not None else None,
                      'median_aff_occupied': round(float(np.median(occ_aff)), 3) if occ_aff else None,
                      'conc': conc}
        print(f"  {tf}: conc={conc} matches={len(allm)} occ={len(occ_aff)} rate={rate}", flush=True)

    rows = [(tf, v['conc'], v['occupancy_rate']) for tf, v in per_tf.items()
            if isinstance(v, dict) and v.get('occupancy_rate') is not None]
    t1, p1 = spearmanr([math.log(r[1]) for r in rows], [r[2] for r in rows])
    t2_rows = [(tf, v) for tf, v in per_tf.items() if isinstance(v, dict) and v.get('median_aff_occupied') is not None]
    t2, p2 = spearmanr([math.log(v['conc']) for _, v in t2_rows], [v['median_aff_occupied'] for _, v in t2_rows])
    a_aff = auroc(pool_pos_aff, pool_neg_aff)
    a_occ = auroc(pool_pos_occ, pool_neg_occ)
    delta = a_occ - a_aff
    verdict = ('T3 PASS (dAUROC>=+0.05)' if delta >= 0.05 else
               ('T3 边缘 (0<d<0.05)' if delta > 0 else 'T3 证伪 (d<=0)'))
    result = {
        'species': 'Saccharomyces cerevisiae (sacCer3)',
        'probe': 'J1 跨物种对照: 正集=transRegCode 峰 ±200bp, 负集=无峰 JASPAR 匹配, 浓度=pax-db v6.1 ppm',
        'date': '2026-12-07',
        'freeze': 'yeast_freeze.json',
        'n_tf': len(rows), 'n_pos_pool': len(pool_pos_aff), 'n_neg_pool': len(pool_neg_aff),
        'T1_occupancy_rate_vs_lnTF': {'rho': round(float(t1), 3), 'p': float(p1), 'n': len(rows),
                                      'expected': 'positive'},
        'T2_occupied_median_affinity_vs_lnTF': {'rho': round(float(t2), 3), 'p': float(p2),
                                                'n': len(t2_rows), 'expected': 'negative'},
        'T3_pooled': {'auroc_affinity': round(a_aff, 4), 'auroc_occupancy': round(a_occ, 4),
                      'delta': round(delta, 4), 'verdict': verdict},
        'per_tf': {tf: v for tf, v in per_tf.items() if isinstance(v, dict)},
    }
    json.dump(result, open(os.path.join(YEAST, 'yeast_j1_strong_result.json'), 'w'), indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in result.items() if k != 'per_tf'}, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()
