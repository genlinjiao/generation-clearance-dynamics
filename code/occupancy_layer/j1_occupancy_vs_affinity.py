#!/usr/bin/env python3
"""正式 J1: 动力学占位模型 vs 纯亲和力模型 (冻结: occupancy_layer_freeze.json)"""
import json, os, math, random
from collections import defaultdict, Counter
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
RT = 0.593
THRESH_FRAC = 0.65
WIN = 100
MIN_SITES = 10
MAX_NEG = 300000
SEED = 20261201

COMP_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


def core_seq(seq):
    import re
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


def load_abundance(source='integrated'):
    fn = 'paxdb_integrated.json' if source == 'integrated' else 'paxdb_taniguchi.json'
    d = json.load(open(os.path.join(BASE, fn)))
    return {x['preferred_name'].lower(): x['abundance'] for x in d if x.get('preferred_name')}


def load_genome():
    seq = ''.join(l for l in open(os.path.join(BASE, 'NC_000913.3.fasta'))
                  if not l.startswith('>')).strip().upper()
    return seq


def build_pwm(cores):
    L = len(cores[0])
    pwm = np.zeros((4, L))
    for c in cores:
        for j, b in enumerate(c):
            if b in COMP_IDX:
                pwm[COMP_IDX[b], j] += 1
    pwm = np.log2((pwm + 1.0) / (len(cores) * 0.25 + 1.0))
    return pwm


def scan(genome_int, pwm, thresh):
    L = pwm.shape[1]
    n = len(genome_int) - L + 1
    if n <= 0:
        return []
    view = np.lib.stride_tricks.sliding_window_view(genome_int, L)
    scores = pwm[view, np.arange(L)].sum(axis=1)
    hits = np.where(scores >= thresh)[0]
    return list(zip(hits.tolist(), scores[hits].tolist()))


def revcomp_int(g):
    comp = np.array([3, 2, 1, 0])[g]
    return comp[::-1].copy()


def auroc(pos_scores, neg_scores):
    all_s = np.array(list(pos_scores) + list(neg_scores))
    order = np.argsort(all_s, kind='mergesort')
    ranks = np.empty(len(all_s))
    ranks[order] = np.arange(1, len(all_s) + 1)
    # 并列取平均秩 (正确处理并列)
    sorted_s = all_s[order]
    i = 0
    while i < len(sorted_s):
        j = i
        while j + 1 < len(sorted_s) and sorted_s[j + 1] == sorted_s[i]:
            j += 1
        if j > i:
            avg = (i + 1 + j + 1) / 2.0
            ranks[order[i:j + 1]] = avg
        i = j + 1
    n_pos = len(pos_scores)
    rp = ranks[:n_pos]
    u = rp.sum() - n_pos * (n_pos + 1) / 2.0
    return u / (n_pos * len(neg_scores))


def main():
    rng = random.Random(SEED)
    curated = load_curated()
    import sys
    source = sys.argv[1] if len(sys.argv) > 1 else 'integrated'
    counts = load_abundance(source)
    genome = load_genome()
    genome_int = np.array([COMP_IDX.get(b, 0) for b in genome])
    rc_int = revcomp_int(genome_int)

    tf_pwms = {}
    excluded = Counter()
    for tf, sites in curated.items():
        conc = counts.get(tf.lower())
        cores = [c for c, _, _ in sites]
        lengths = Counter(len(c) for c in cores)
        L, n = lengths.most_common(1)[0]
        cores_L = [c for c in cores if len(c) == L]
        if conc is None:
            excluded['无浓度数据'] += 1
            continue
        if n < MIN_SITES or L < 6 or L > 40:
            excluded['位点不足或长度异常'] += 1
            continue
        pwm = build_pwm(cores_L)
        tf_pwms[tf] = {'pwm': pwm, 'L': L, 'conc': conc, 'n_sites': n, 'sites': sites}
    print(f'入组 TF: {len(tf_pwms)} | 排除: {dict(excluded)}', flush=True)

    pos_aff, pos_occ = [], []
    neg_aff, neg_occ = [], []
    per_tf = {}
    for tf, info in sorted(tf_pwms.items()):
        pwm, L, conc = info['pwm'], info['L'], info['conc']
        thresh = THRESH_FRAC * pwm.sum(axis=0).max()
        smax = pwm.sum(axis=0).max()
        fwd = scan(genome_int, pwm, thresh)
        rev = scan(revcomp_int(genome_int), pwm, thresh)
        n_tot = len(genome)
        rev_mapped = [(n_tot - pos - L, s) for (pos, s) in rev]
        allm = {}
        for pos, s in fwd + rev_mapped:
            if pos not in allm or s > allm[pos]:
                allm[pos] = s
        s01_all = {pos: min(1.0, s / smax) for pos, s in allm.items()}
        ltf = math.log(conc)
        cur_sites = info['sites']
        n_pos_tf = 0
        for pos in sorted(s01_all):
            s01 = s01_all[pos]
            occ = any(cl - WIN <= pos <= cr + WIN for (c, cl, cr) in cur_sites)
            so = s01 + ltf / 10.0
            if occ:
                pos_aff.append(s01)
                pos_occ.append(so)
                n_pos_tf += 1
            else:
                neg_aff.append(s01)
                neg_occ.append(so)
        pos_s = [s01_all[pos] for pos in sorted(s01_all)
                 if any(cl - WIN <= pos <= cr + WIN for (c, cl, cr) in cur_sites)]
        neg_s = [s01_all[pos] for pos in sorted(s01_all)
                 if not any(cl - WIN <= pos <= cr + WIN for (c, cl, cr) in cur_sites)]
        a_tf = auroc(pos_s, neg_s) if pos_s and neg_s else None
        per_tf[tf] = {'n_matches': len(allm), 'n_curated_modal': len(cores_L),
                      'n_pos': n_pos_tf, 'conc': conc, 'auroc_within': a_tf}
        print(f'  {tf}: conc={conc} matches={len(allm)} pos={n_pos_tf}', flush=True)

    if len(neg_aff) > MAX_NEG:
        idx = rng.sample(range(len(neg_aff)), MAX_NEG)
        neg_aff = [neg_aff[i] for i in idx]
        neg_occ = [neg_occ[i] for i in idx]

    a_aff = auroc(pos_aff, neg_aff)
    a_occ = auroc(pos_occ, neg_occ)
    delta = a_occ - a_aff
    verdict = ('J1 PASS (dAUROC>=+0.05)' if delta >= 0.05 else
               ('J1 边缘 (0<dAUROC<0.05)' if delta > 0 else 'J1 证伪 (dAUROC<=0)'))
    result = {
        'probe': '正式 J1: 动力学占位模型 vs 纯亲和力模型',
        'date': '2026-12-01',
        'freeze': 'occupancy_layer_freeze.json',
        'n_tf': len(tf_pwms), 'n_pos': len(pos_aff), 'n_neg': len(neg_aff),
        'excluded': dict(excluded),
        'auroc_affinity': round(a_aff, 4),
        'auroc_occupancy': round(a_occ, 4),
        'delta_auroc': round(delta, 4),
        'verdict': verdict,
        'per_tf': per_tf,
        'concentration_source': f'pax-db {source} dataset',
        'note': 'M_occupancy 排序 = 亲和力归一分 + ln[TF]/10 (theta 单调变换); '
                '并列秩已取平均; 负样本下采样至 300k (seed 20261201)'
    }
    fp = os.path.join(BASE, 'j1_occupancy_vs_affinity_result.json')
    json.dump(result, open(fp, 'w'), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in result.items() if k != 'per_tf'},
                     ensure_ascii=False, indent=1))
    print('written:', fp)


if __name__ == '__main__':
    main()
