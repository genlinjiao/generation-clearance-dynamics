#!/usr/bin/env python3
"""扩 PWM 覆盖: 用 Lally 2025 发表的 Galagan 能量权重矩阵 (RegulonDB GALAGAN 源) 覆盖 Lally 51 个 TF,
   重做同研究 J1 (与 j1_lally_same_study.py 同检验, 但亲和力代理从 TF-RISet PWM 换成 Galagan WM).

来源: Lally et al. 2025 Nature Communications 数据可用性 -> RegulonDB:
  https://regulondb.ccg.unam.mx/media/raw/datasets/galagan_chip_seq/all_weight_matrices/{tf}_WM.csv
  (4 碱基 × 25 位点的能量矩阵; 正 = 有利)。全部 51 个 Lally TF 都有矩阵 (旧 TF-RISet PWM 只覆盖 8 个).

检验同 j1_strong / j1_lally_same_study:
  matches = 全基因组打分 (正反链取大) >= 0.65 * smax (smax = sum_pos max_base WM)
  occupied = match 落在 Lally native peak 中心 ±200 bp 内
  unoccupied = 既不 near peak 也不在策展位点窗口 (±100 bp)
  occupancy_rate = n_occ / n_matches;  median_aff_occupied;  auroc_occ_vs_unocc_affinity
  T1 occupancy_rate × ln(conc) (预期 +); T2 median_aff × ln(conc) (预期 −); T3 pooled AUROC (Δ>=+0.05 过)
  gate = 位点内区分度 AUROC (match 中 curated-window vs 其余), >=0.70 才入面板 (沿用旧 gate).
"""
import csv
import importlib.util
import json
import math
import os

import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
WM_DIR = os.path.join(BASE, 'galagan_wm')
MIN_GATE = 0.70
MIN_MATCHES = 10
THRESH_FRAC = 0.65
PEAK_WIN = 200
CUR_WIN = 100
OUT = os.path.join(BASE, 'j1_lally_galagan_result.json')

_spec = importlib.util.spec_from_file_location('j1occ', os.path.join(BASE, 'j1_occupancy_vs_affinity.py'))
_j1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_j1)
_spec2 = importlib.util.spec_from_file_location('inv', os.path.join(BASE, 'invitro_dose_test.py'))
_inv = importlib.util.module_from_spec(_spec2); _spec2.loader.exec_module(_inv)

COMP_IDX = _j1.COMP_IDX


def scores_all(g, pwm):
    L = pwm.shape[1]
    out = np.empty(len(g) - L + 1, dtype=np.float32)
    ar = np.arange(L)
    for s in range(0, len(out), 400000):
        n = min(400000, len(out) - s)
        v = np.lib.stride_tricks.sliding_window_view(g[s:s + n + L - 1], L)[:n]
        out[s:s + n] = pwm[v, ar].sum(axis=1)
    return out


def rank_auc(pos, neg):
    if len(pos) == 0 or len(neg) == 0:
        return float('nan')
    all_s = np.concatenate([pos, neg])
    r = sps.rankdata(all_s)
    n_pos = len(pos)
    return float((r[:n_pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * len(neg)))


def load_wm(tf):
    rows = list(csv.reader(open(os.path.join(WM_DIR, tf + '_WM.csv'))))
    L = len(rows[0]) - 1
    wm = np.zeros((4, L))
    for r in rows[1:]:
        wm[COMP_IDX[r[0]]] = np.array([float(x) for x in r[1:1 + L]])
    return wm


def load_lally():
    man = json.load(open(os.path.join(BASE, 'vivo_manifest.json'), encoding='utf-8'))
    cache = os.path.join(BASE, 'vivo_cache')
    out = {}
    for e in man:
        if not e.get('file'):
            continue
        fn = os.path.join(cache, e['file'])
        if not (os.path.exists(fn) and os.path.getsize(fn) > 200):
            continue
        peaks = [p for p in _inv.load_gff(fn) if not _inv.is_artifact((p['start'], p['end']))]
        rec = out.setdefault(e['tf'], {'native': [], 'inducible': [], 'n_native': 0})
        rec[e['mode']].extend(peaks)
        if e['mode'] == 'native':
            rec['n_native'] += 1
    return out


def main():
    curated = _j1.load_curated()
    cur_lower = {k.lower(): k for k in curated}
    conc_int = _j1.load_abundance('integrated')
    genome = _j1.load_genome()
    g_int = np.array([COMP_IDX.get(b, 0) for b in genome], dtype=np.int32)
    rc_int = _j1.revcomp_int(g_int)
    lally = load_lally()
    tfs = sorted(lally)

    per_tf = {}
    for tf in tfs:
        rec = {'tf': tf, 'n_peaks_native': len(lally[tf]['native']),
               'n_peaks_inducible': len(lally[tf]['inducible'])}
        wm = load_wm(tf)
        smax = float(wm.max(axis=0).sum())
        th = THRESH_FRAC * smax
        fwd = scores_all(g_int, wm)
        rev = scores_all(rc_int, wm)
        best = np.maximum(fwd, rev[::-1])
        mpos = np.where(best >= th)[0]
        mask = np.zeros(len(best), dtype=bool)
        cname = cur_lower.get(tf.lower())
        if cname:
            for _, cl, cr in curated[cname]:
                mask[max(0, cl - CUR_WIN):min(len(mask), cr + CUR_WIN + 1)] = True
        inwin = mask[mpos]
        gate = rank_auc(best[mpos][inwin], best[mpos][~inwin]) if inwin.any() and (~inwin).any() else float('nan')
        rec.update({'motif_len': int(wm.shape[1]), 'smax': round(smax, 3),
                    'n_matches': int(len(mpos)), 'gate_auroc_within': round(gate, 3) if not math.isnan(gate) else None,
                    'conc_integrated': conc_int.get(tf.lower())})
        peaks = lally[tf]['native']
        if len(peaks) and len(mpos):
            cent = np.array([(p['start'] + p['end']) / 2.0 for p in peaks])
            d, _ = cKDTree(cent.reshape(-1, 1)).query(mpos.reshape(-1, 1).astype(float), k=1)
            near = d <= PEAK_WIN
            n_occ = int(near.sum()); unocc = (~near) & (~inwin)
            rec['n_occupied'] = n_occ
            rec['occupancy_rate'] = round(n_occ / max(1, len(mpos)), 5)
            s01 = np.minimum(1.0, best[mpos] / smax)
            if n_occ:
                rec['median_aff_occupied'] = round(float(np.median(s01[near])), 3)
            rec['auroc_occ_vs_unocc_affinity'] = round(rank_auc(s01[near], s01[unocc]), 3) if n_occ and unocc.any() else None
        per_tf[tf] = rec
        print(f'{tf:8s} L={wm.shape[1]} matches={len(mpos):5d} gate={rec["gate_auroc_within"]} '
              f'occ={rec.get("n_occupied")} rate={rec.get("occupancy_rate")} conc={rec["conc_integrated"]}', flush=True)

    def ok(r):
        return (r.get('gate_auroc_within') is not None and r['gate_auroc_within'] >= MIN_GATE
                and r.get('conc_integrated') is not None
                and MIN_MATCHES <= r.get('n_matches', 0) <= 50000 and 'occupancy_rate' in r)

    panel = [t for t in tfs if ok(per_tf[t])]
    gate_ge = [t for t in tfs if per_tf[t].get('gate_auroc_within') is not None and per_tf[t]['gate_auroc_within'] >= MIN_GATE]
    panel_min5 = [t for t in tfs if (per_tf[t].get('gate_auroc_within') is not None and per_tf[t]['gate_auroc_within'] >= MIN_GATE
                  and per_tf[t].get('conc_integrated') is not None and 5 <= per_tf[t].get('n_matches', 0) <= 50000 and 'occupancy_rate' in per_tf[t])]

    def run_tests(pl):
        pl = [t for t in pl if 'occupancy_rate' in per_tf[t]]
        if len(pl) < 3:
            return {'n': len(pl), 'note': 'too few'}
        rows = [per_tf[t] for t in pl]
        c = np.array([r['conc_integrated'] for r in rows], float)
        rate = np.array([r['occupancy_rate'] for r in rows], float)
        med = np.array([r.get('median_aff_occupied', np.nan) for r in rows], float)
        t1 = sps.spearmanr(np.log(c), rate)
        okm = ~np.isnan(med)
        t2 = sps.spearmanr(np.log(c[okm]), med[okm]) if okm.sum() >= 3 else (float('nan'), float('nan'))
        return {'n': len(rows), 'T1_rho': round(float(t1[0]), 3), 'T1_p': float(t1[1]),
                'T2_rho': round(float(t2[0]), 3), 'T2_p': float(t2[1]), 'n_T2': int(okm.sum())}

    res = {'probe': '扩 PWM 覆盖: Lally Galagan 能量矩阵 × 同研究 J1', 'date': '2026-12-17',
           'source': 'RegulonDB GALAGAN weight matrices (Lally 2025 Data availability)',
           'n_lally_tfs': len(tfs), 'n_with_wm': sum(1 for t in tfs if os.path.exists(os.path.join(WM_DIR, t + '_WM.csv'))),
           'n_gate_ge_0.70': len(gate_ge), 'gate_ge_0.70': gate_ge,
           'panel_gate_ge_0.70_minmatches10': panel, 'n_panel': len(panel),
           'tests_panel': run_tests(panel) if panel else None,
           'panel_minmatches5': panel_min5, 'tests_panel_minmatches5': run_tests(panel_min5) if panel_min5 else None,
           'tests_all_wm': run_tests(tfs),
           'per_tf': per_tf}
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('\npanel:', panel)
    print(json.dumps({k: v for k, v in res.items() if k != 'per_tf'}, ensure_ascii=False, indent=1))
    print('written:', OUT)


if __name__ == '__main__':
    main()
