#!/usr/bin/env python3
"""J1 同研究重做: Lally 2025 51-TF 体内面板 (native 启动子 ChIP) × PWM 亲和力 × 浓度 (2026-12-17)

动机: 旧 J1 强形式 (BAUMGART ChIP 峰 × Taniguchi 浓度, n=10) 有两个弱点:
  (1) 跨研究 ChIP 可比性差 (同因子跨研究峰几乎不重合, Fur 同补铁三数据集 Jaccard=0.00);
  (2) n=10 功效不足 (需 |rho|>=0.65).
本脚本改用单一研究 (Lally 2025, GSE268698) 的体内 native 启动子 ChIP 峰做占位 (同一流程、同一研究),
去除 (1); PWM 仍从 TF-RISet 策展位点建 (与 Lally 独立).

入组: TF ∈ Lally 51 体内面板 (有 native 峰); PWM 可建 (TF-RISet 策展位点 >= MIN_SITES=10,
      模态长度 6..40); motif 门槛通过 (位点内区分度 AUROC >= 0.70); 浓度可得 (pax-db integrated).
判定 (同 j1_strong): T1 occupancy_rate × ln(conc) (预期 +);
      T2 占位位点中位亲和力 × ln(conc) (预期 −); T3 池化 AUROC (affinity vs affinity+conc 项), Δ≥+0.05 过.
敏感度: 浓度源 = Schmidt 2016 21/22 条件拷贝数 (Table S6, 条件 Glycerol / Glucose); 占位 = native ∪ inducible.
"""
import gzip
import importlib.util
import json
import math
import os
import re
from collections import defaultdict, Counter

import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
MIN_SITES = 10
THRESH_FRAC = 0.65
PEAK_WIN = 200
CUR_WIN = 100
OUT = os.path.join(BASE, 'j1_lally_same_study_result.json')

_spec = importlib.util.spec_from_file_location('j1occ', os.path.join(BASE, 'j1_occupancy_vs_affinity.py'))
_j1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_j1)
_spec2 = importlib.util.spec_from_file_location('inv', os.path.join(BASE, 'invitro_dose_test.py'))
_inv = importlib.util.module_from_spec(_spec2); _spec2.loader.exec_module(_inv)

COMP_IDX = _j1.COMP_IDX


def scores_all(g, pwm):
    """全基因组逐位置 motif 分数 (分块, 与诊断脚本同一算式)."""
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


def load_lally():
    """tf -> {'native': [peak...], 'inducible': [...]} (vivo_manifest + vivo_cache)"""
    man = json.load(open(os.path.join(BASE, 'vivo_manifest.json'), encoding='utf-8'))
    cache = os.path.join(BASE, 'vivo_cache')
    out = defaultdict(lambda: {'native': [], 'inducible': [], 'n_native_samples': 0})
    for e in man:
        if not e.get('file'):
            continue
        fn = os.path.join(cache, e['file'])
        if not (os.path.exists(fn) and os.path.getsize(fn) > 200):
            continue
        peaks = [p for p in _inv.load_gff(fn) if not _inv.is_artifact((p['start'], p['end']))]
        out[e['tf']][e['mode']].extend(peaks)
        if e['mode'] == 'native':
            out[e['tf']]['n_native_samples'] += 1
    return out


def load_schmidt():
    """gene -> {condition: copies/cell} (Table S6, 第一块条件列 7..28)."""
    import openpyxl
    wb = openpyxl.load_workbook(os.path.join(BASE, 'schmidt_supp_tables.xlsx'),
                                read_only=True, data_only=True)
    ws = wb['Table S6']
    it = ws.iter_rows(min_row=3, values_only=True)
    hdr = [str(h).strip() if h is not None else '' for h in next(it)]
    gi = hdr.index('Gene')
    cond_cols = [(h, i) for i, h in enumerate(hdr) if 7 <= i <= 28 and h]
    data = {}
    for r in it:
        g = r[gi]
        if not g:
            continue
        g = str(g).strip()
        d = {}
        for h, i in cond_cols:
            v = r[i]
            if isinstance(v, (int, float)) and not (isinstance(v, float) and math.isnan(v)):
                d[h] = float(v)
        if d:
            data[g] = d
    return data, [h for h, _ in cond_cols]


def main():
    curated = _j1.load_curated()
    conc_int = _j1.load_abundance('integrated')
    schmidt, schmidt_conds = load_schmidt()
    schmidt_lower = {k.lower(): k for k in schmidt}
    genome = _j1.load_genome()
    g_int = np.array([COMP_IDX.get(b, 0) for b in genome], dtype=np.int32)
    rc_int = _j1.revcomp_int(g_int)
    n_tot = len(g_int)
    lally = load_lally()
    cur_lower = {k.lower(): k for k in curated}
    tfs_lally = sorted(lally)
    print(f'genome {n_tot} bp | Lally TFs {len(tfs_lally)} | Schmidt conditions {len(schmidt_conds)}', flush=True)

    per_tf = {}
    pool_aff_pos, pool_aff_neg, pool_occ_pos, pool_occ_neg = [], [], [], []
    for tf in tfs_lally:
        rec = {'tf': tf, 'n_peaks_native': len(lally[tf]['native']),
               'n_peaks_inducible': len(lally[tf]['inducible']),
               'n_native_samples': lally[tf]['n_native_samples']}
        cname = cur_lower.get(tf.lower())
        if cname is None:
            rec['excluded'] = 'no curated sites in TF-RISet'
            per_tf[tf] = rec; continue
        sites = curated[cname]
        cores = [c for c, _, _ in sites]
        lengths = Counter(len(c) for c in cores)
        L, n_modal = lengths.most_common(1)[0]
        rec.update({'curated_name': cname, 'n_curated_sites': len(sites),
                    'motif_length': int(L), 'n_modal': int(n_modal)})
        if n_modal < MIN_SITES or L < 6 or L > 40:
            rec['excluded'] = f'curated sites < {MIN_SITES} or bad length (n={n_modal}, L={L})'
            per_tf[tf] = rec; continue
        pwm = _j1.build_pwm([c for c in cores if len(c) == L])
        smax = float(pwm.max(axis=0).sum())
        fwd = scores_all(g_int, pwm)
        rev = scores_all(rc_int, pwm)
        best = np.maximum(fwd, rev[::-1])
        th = THRESH_FRAC * smax
        mpos = np.where(best >= th)[0]
        mask = np.zeros(len(best), dtype=bool)
        for _, cl, cr in sites:
            mask[max(0, cl - CUR_WIN): min(len(mask), cr + CUR_WIN + 1)] = True
        # motif gate: 位点内区分度 AUROC (matched positions: window vs outside), as diagnostics
        inwin = mask[mpos]
        gate = rank_auc(best[mpos][inwin], best[mpos][~inwin]) if inwin.any() and (~inwin).any() else float('nan')
        rec.update({'n_matches': int(len(mpos)), 'gate_auroc_within': round(gate, 3)})

        # occupancy vs Lally native peaks (peak centre ±200 bp, same as j1_strong)
        peaks = lally[tf]['native']
        if len(peaks) == 0:
            rec['excluded'] = 'no native peaks'
            per_tf[tf] = rec; continue
        cent = np.array([(p['start'] + p['end']) / 2.0 for p in peaks])
        tree = cKDTree(cent.reshape(-1, 1))
        d, _ = tree.query(mpos.reshape(-1, 1).astype(float), k=1)
        near_peak = d <= PEAK_WIN
        n_occ = int(near_peak.sum())
        unocc = (~near_peak) & (~inwin)
        rec.update({'n_occupied': n_occ, 'n_unoccupied': int(unocc.sum()),
                    'occupancy_rate': round(n_occ / max(1, len(mpos)), 5),
                    'occupancy_rate_clean': round(n_occ / max(1, n_occ + int(unocc.sum())), 5)})
        s01 = np.minimum(1.0, best[mpos] / smax)
        if n_occ:
            rec['median_aff_occupied'] = round(float(np.median(s01[near_peak])), 3)
        rec['auroc_occ_vs_unocc_affinity'] = round(rank_auc(s01[near_peak], s01[unocc]), 3) if n_occ and unocc.any() else None
        if gate >= 0.70 and conc_int.get(tf.lower()) is not None and n_occ > 0 and unocc.any():
            off = math.log(conc_int[tf.lower()]) / 10.0
            pool_aff_pos.append(s01[near_peak]); pool_aff_neg.append(s01[unocc])
            pool_occ_pos.append(s01[near_peak] + off); pool_occ_neg.append(s01[unocc] + off)

        # concentrations
        rec['conc_integrated'] = conc_int.get(tf.lower())
        gname = schmidt_lower.get(tf.lower())
        if gname:
            rec['schmidt_glycerol'] = schmidt[gname].get('Glycerol')
            rec['schmidt_glucose'] = schmidt[gname].get('Glucose')
            rec['schmidt_lb'] = schmidt[gname].get('LB')
        per_tf[tf] = rec
        print(f'{tf:8s} sites={len(sites):3d} L={L:2d} matches={len(mpos):7d} gate={gate:.3f} '
              f'occ={n_occ:4d} rate={rec["occupancy_rate"]:.4f} conc_int={rec["conc_integrated"]}', flush=True)

    # ---- panels and tests ----
    def panel_ok(r):
        return (('excluded' not in r) and r.get('gate_auroc_within', 0) == r.get('gate_auroc_within', 0)
                and r['gate_auroc_within'] >= 0.70 and r.get('conc_integrated') is not None)

    def run_tests(panel, conc_key):
        rows = [per_tf[t] for t in panel]
        c = np.array([r[conc_key] for r in rows], float)
        rate = np.array([r['occupancy_rate'] for r in rows], float)
        med = np.array([r.get('median_aff_occupied', np.nan) for r in rows], float)
        t1 = sps.spearmanr(np.log(c), rate)
        ok = ~np.isnan(med)
        t2 = sps.spearmanr(np.log(c[ok]), med[ok]) if ok.sum() >= 3 else (float('nan'), float('nan'))
        return {'n': len(rows), 'T1_rho': round(float(t1[0]), 3), 'T1_p': float(t1[1]),
                'T2_rho': round(float(t2[0]), 3), 'T2_p': float(t2[1]), 'n_T2': int(ok.sum())}

    gate_panel = [t for t in tfs_lally if panel_ok(per_tf[t])]
    pwm_panel = [t for t in tfs_lally if 'excluded' not in per_tf[t]]
    print('\ngate-pass panel:', gate_panel, flush=True)
    print('pwm-buildable panel:', pwm_panel, flush=True)

    def pooled_test():
        if not pool_aff_pos:
            return None
        a_aff = rank_auc(np.concatenate(pool_aff_pos), np.concatenate(pool_aff_neg))
        a_occ = rank_auc(np.concatenate(pool_occ_pos), np.concatenate(pool_occ_neg))
        return {'auroc_aff': round(a_aff, 4), 'auroc_occ_plus_conc': round(a_occ, 4),
                'delta': round(a_occ - a_aff, 4),
                'n_pos': int(sum(map(len, pool_aff_pos))), 'n_neg': int(sum(map(len, pool_aff_neg)))}

    def peak_count_test():
        rows = [(tf, conc_int.get(tf.lower()), len(lally[tf]['native']), len(lally[tf]['inducible']))
                for tf in tfs_lally if conc_int.get(tf.lower()) is not None]
        c = np.log(np.array([r[1] for r in rows], float))
        an = np.array([r[2] for r in rows], float)
        ai = np.array([r[3] for r in rows], float)
        t = sps.spearmanr(c, an); ti = sps.spearmanr(c, ai)
        return {'n': len(rows), 'native_peak_count_rho': round(float(t[0]), 3), 'native_peak_count_p': float(t[1]),
                'inducible_peak_count_rho': round(float(ti[0]), 3), 'inducible_peak_count_p': float(ti[1])}

    res = {
        'probe': 'J1 同研究重做: Lally 2025 51-TF 体内面板 (native 峰) × PWM 亲和力 × 浓度',
        'date': '2026-12-17',
        'data': {'occupancy': 'vivo_manifest.json + vivo_cache/ (Lally 2025, GSE268698; native 启动子 ChIP 峰, artifact regions excluded)',
                 'affinity': 'TF-RISet.txt curated sites -> PWM (modal length, >=10 sites, threshold 0.65 x smax)',
                 'concentration': 'pax-db integrated (ppm), primary; Schmidt 2016 Table S6 copies/cell (Glycerol/Glucose/LB), sensitivity'},
        'n_lally_tfs': len(tfs_lally), 'n_pwm_buildable': len(pwm_panel),
        'gate_panel': gate_panel, 'n_gate_panel': len(gate_panel),
        'tests_gate_panel': {
            'integrated': run_tests(gate_panel, 'conc_integrated') if gate_panel else None,
            'schmidt_glycerol': run_tests([t for t in gate_panel if per_tf[t].get('schmidt_glycerol')], 'schmidt_glycerol') if gate_panel else None,
            'schmidt_glucose': run_tests([t for t in gate_panel if per_tf[t].get('schmidt_glucose')], 'schmidt_glucose') if gate_panel else None,
        },
        'tests_pwm_panel_integrated': run_tests(pwm_panel, 'conc_integrated') if pwm_panel else None,
        'T3_pooled_integrated': pooled_test(),
        'secondary_peak_count_vs_concentration': peak_count_test(),
        'per_tf': per_tf,
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'per_tf'}, ensure_ascii=False, indent=1))
    print('written:', OUT)


if __name__ == '__main__':
    main()
