#!/usr/bin/env python3
"""占位层 J1 独立亲和力口径复核 (2026-12-17)

冻结: j1_indep_proxy_freeze.json (先于本脚本写入).
三个独立口径:
  A. PRODORIC E. coli 权重矩阵 (prodoric_matrix_list_20261217.json) — 严格面板 8 覆盖 6
  B. TF-RISet PWM (j1_lally_same_study_result.json per_tf) — 覆盖 7
  C. BLI 实测 Kd (Lally MOESM10 + MOESM9) — 仅 2 个体内 TF 各位点级
主测试: T1 占位率 x ln 浓度 (预期 +), T2 占位位点中位亲和力 x ln 浓度 (预期 -).
"""
import hashlib
import importlib.util
import json
import math
import os

import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_indep_proxy_freeze.json')
OUT = os.path.join(BASE, 'j1_indep_proxy_result.json')
PRODORIC = os.path.join(BASE, 'prodoric_matrix_list_20261217.json')
STRICT = os.path.join(BASE, 'j1_strict_confirm_result.json')
SAME_STUDY = os.path.join(BASE, 'j1_lally_same_study_result.json')
SUPP_DIR = '/Users/jiaogenlin/Projects/ai-half/data/occupancy/continuous_dose_20261214/source_supplements'

THRESH = 0.65
PEAK_WIN = 200
CUR_WIN = 100


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


j1 = _load('j1occ', 'j1_occupancy_vs_affinity.py')
jlg = _load('jlg', 'j1_lally_galagan.py')
cdt = _load('cdt', 'continuous_dose_test.py')


def spearman(x, y):
    r = sps.spearmanr(x, y)
    return round(float(r.statistic), 3), float(r.pvalue)


def main():
    freeze = json.load(open(FREEZE, encoding='utf-8'))
    freeze_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    strict = json.load(open(STRICT, encoding='utf-8'))
    same = json.load(open(SAME_STUDY, encoding='utf-8'))
    panel = strict['panel']
    gal = strict['per_tf_flat_065']
    print('frozen panel:', panel, flush=True)

    # ---------- common data ----------
    curated = j1.load_curated()
    cur_lower = {k.lower(): k for k in curated}
    conc = j1.load_abundance('integrated')
    genome = j1.load_genome()
    g_int = np.array([j1.COMP_IDX.get(b, 0) for b in genome], dtype=np.int32)
    rc_int = j1.revcomp_int(g_int)
    lally = jlg.load_lally()
    lally_keys = {k.lower(): k for k in lally}

    # ---------- A. PRODORIC ----------
    prod_all = json.load(open(PRODORIC, encoding='utf-8'))
    prod_ec = [x for x in prod_all if 'Escherichia coli' in x['organism']['name']]
    assert len(prod_ec) > 50, len(prod_ec)
    prod_tf = {}
    for tf in panel:
        hit = [x for x in prod_ec if (x['name'] or '').lower() == tf.lower()]
        if not hit:
            prod_tf[tf] = {'available': False}
            continue
        x = hit[0]
        pwm = x['pwm']
        wm = np.array([pwm['A'], pwm['C'], pwm['G'], pwm['T']], dtype=float)
        smax = float(wm.max(axis=0).sum())
        best = np.maximum(jlg.scores_all(g_int, wm), jlg.scores_all(rc_int, wm)[::-1])
        mpos = np.where(best >= THRESH * smax)[0]
        cname = cur_lower.get(tf.lower())
        mask = np.zeros(len(best), dtype=bool)
        if cname:
            for _, cl, cr in curated[cname]:
                mask[max(0, cl - CUR_WIN): min(len(mask), cr + CUR_WIN + 1)] = True
        inwin = mask[mpos]
        gate = (jlg.rank_auc(best[mpos][inwin], best[mpos][~inwin])
                if inwin.any() and (~inwin).any() else float('nan'))
        peaks = lally.get(lally_keys.get(tf.lower()), {}).get('native', [])
        rec = {'available': True, 'mx': x['mx'], 'motif_len': int(wm.shape[1]),
               'consensus': x.get('consensus'),
               'n_matches': int(len(mpos)),
               'gate_auroc_within': round(float(gate), 3) if not math.isnan(gate) else None,
               'conc_integrated': conc.get(tf.lower())}
        if peaks and len(mpos):
            cent = np.array([(q['start'] + q['end']) / 2.0 for q in peaks])
            d, _ = cKDTree(cent.reshape(-1, 1)).query(mpos.reshape(-1, 1).astype(float))
            near = d <= PEAK_WIN
            n_occ = int(near.sum())
            unocc = (~near) & (~inwin)
            s01 = np.minimum(1.0, best[mpos] / smax)
            rec.update({'n_occupied': n_occ, 'occupancy_rate': round(n_occ / max(1, len(mpos)), 6),
                        'unoccupied_n': int(unocc.sum())})
            if n_occ:
                rec['median_aff_occupied'] = round(float(np.median(s01[near])), 3)
            rec['auroc_occ_vs_unocc_affinity'] = (round(jlg.rank_auc(s01[near], s01[unocc]), 3)
                                                   if n_occ and unocc.any() else None)
        prod_tf[tf] = rec
        print('PRODORIC', tf, rec, flush=True)

    prod_panel = [t for t in panel if prod_tf[t].get('available') and 'occupancy_rate' in prod_tf[t]]

    def tests_from(panel_list, rate_of, med_of, conc_of):
        if len(panel_list) < 3:
            return {'n': len(panel_list), 'note': 'too few'}
        c = np.log(np.array([conc_of(t) for t in panel_list], float))
        r = np.array([rate_of(t) for t in panel_list], float)
        t1 = sps.spearmanr(c, r)
        med = [med_of(t) for t in panel_list]
        ok = [i for i, m in enumerate(med) if m is not None]
        out = {'n': len(panel_list), 'T1_rho': round(float(t1.statistic), 3), 'T1_p': float(t1.pvalue)}
        if len(ok) >= 3:
            t2 = sps.spearmanr(c[ok], np.array([med[i] for i in ok], float))
            out.update({'T2_rho': round(float(t2.statistic), 3), 'T2_p': float(t2.pvalue), 'n_T2': len(ok)})
        else:
            out.update({'T2_note': 'n<3', 'n_T2': len(ok)})
        return out

    prod_tests = tests_from(prod_panel,
                            lambda t: prod_tf[t]['occupancy_rate'],
                            lambda t: prod_tf[t].get('median_aff_occupied'),
                            lambda t: prod_tf[t]['conc_integrated'])

    # Galagan on same subset (from strict result)
    gal_sub = tests_from(prod_panel,
                         lambda t: gal[t]['occupancy_rate'],
                         lambda t: gal[t].get('median_aff_occupied'),
                         lambda t: gal[t]['conc_integrated'])

    # ---------- B. TF-RISet PWM (from 1a result) ----------
    stf = same['per_tf']
    pwm_panel = [t for t in panel if t in stf and stf[t].get('occupancy_rate') is not None]
    pwm_tests = tests_from(pwm_panel,
                           lambda t: stf[t]['occupancy_rate'],
                           lambda t: stf[t].get('median_aff_occupied'),
                           lambda t: stf[t]['conc_integrated'])

    # ---------- compare proxies on shared 6 ----------
    shared = sorted(set(prod_panel) & set(pwm_panel))
    def rankcorr(a, b):
        a = [x for x in a]; b = [x for x in b]
        if len(a) < 3: return None
        r = sps.spearmanr(a, b)
        return {'n': len(a), 'rho': round(float(r.statistic), 3), 'p': float(r.pvalue)}
    cmp = {
        'shared_tfs': shared,
        'occupancy_rate_rank_corr_Galagan_vs_PRODORIC': rankcorr(
            [gal[t]['occupancy_rate'] for t in shared],
            [prod_tf[t]['occupancy_rate'] for t in shared]),
        'gate_rank_corr_Galagan_vs_PRODORIC': rankcorr(
            [gal[t].get('gate_auroc_within') or 0 for t in shared],
            [prod_tf[t].get('gate_auroc_within') or 0 for t in shared]),
    }
    ok_med = [t for t in shared if gal[t].get('median_aff_occupied') is not None and prod_tf[t].get('median_aff_occupied') is not None]
    cmp['median_aff_rank_corr_Galagan_vs_PRODORIC'] = rankcorr(
        [gal[t]['median_aff_occupied'] for t in ok_med],
        [prod_tf[t]['median_aff_occupied'] for t in ok_med]) if len(ok_med) >= 3 else {'n': len(ok_med)}

    # ---------- T3 pooled PRODORIC ----------
    # (recompute occupancy pools: reuse loop values? redo cheaply)
    pool = {'pos_aff': [], 'neg_aff': [], 'pos_occ': [], 'neg_occ': []}
    for tf in prod_panel:
        if prod_tf[tf].get('n_occupied', 0) <= 0:
            continue
        x = [y for y in prod_ec if y['name'].lower() == tf.lower()][0]
        pwm = x['pwm']
        wm = np.array([pwm['A'], pwm['C'], pwm['G'], pwm['T']], dtype=float)
        smax = float(wm.max(axis=0).sum())
        best = np.maximum(jlg.scores_all(g_int, wm), jlg.scores_all(rc_int, wm)[::-1])
        mpos = np.where(best >= THRESH * smax)[0]
        cname = cur_lower.get(tf.lower())
        mask = np.zeros(len(best), dtype=bool)
        if cname:
            for _, cl, cr in curated[cname]:
                mask[max(0, cl - CUR_WIN): min(len(mask), cr + CUR_WIN + 1)] = True
        inwin = mask[mpos]
        peaks = lally.get(lally_keys.get(tf.lower()), {}).get('native', [])
        cent = np.array([(q['start'] + q['end']) / 2.0 for q in peaks])
        d, _ = cKDTree(cent.reshape(-1, 1)).query(mpos.reshape(-1, 1).astype(float))
        near = d <= PEAK_WIN
        unocc = (~near) & (~inwin)
        s01 = np.minimum(1.0, best[mpos] / smax)
        off = math.log(prod_tf[tf]['conc_integrated']) / 10.0
        pool['pos_aff'].append(s01[near]); pool['neg_aff'].append(s01[unocc])
        pool['pos_occ'].append(s01[near] + off); pool['neg_occ'].append(s01[unocc] + off)
    T3_prod = None
    if pool['pos_aff']:
        a_aff = jlg.rank_auc(np.concatenate(pool['pos_aff']), np.concatenate(pool['neg_aff']))
        a_occ = jlg.rank_auc(np.concatenate(pool['pos_occ']), np.concatenate(pool['neg_occ']))
        T3_prod = {'auroc_affinity': round(a_aff, 4), 'auroc_affinity_plus_conc': round(a_occ, 4),
                   'delta': round(a_occ - a_aff, 4),
                   'n_pos': int(sum(map(len, pool['pos_aff']))),
                   'n_neg': int(sum(map(len, pool['neg_aff'])))}

    # ---------- C. BLI Kd site-level ----------
    G = genome
    sites_ref, kd = cdt.reference_sites(len(G), G)
    # kd keys (oligo_tf, idx, tested_tf)
    bli_rows = []
    for (otf, idx), reg in sites_ref.items():
        if reg is None:
            continue
        a, b, strand = reg
        c0 = (a + b) / 2.0
        k = [v for (kk, i, tt), v in kd.items() if kk == otf and i == idx and tt == otf]
        row = {'tf': otf, 'idx': idx, 'start': int(a), 'end': int(b), 'strand': strand,
               'kd_nM': (k[0] if k else None), 'in_strict_panel': otf.lower() in [p.lower() for p in panel]}
        key = lally_keys.get(otf.lower())
        if key is not None and lally[key]['native']:
            cent = np.array([(q['start'] + q['end']) / 2.0 for q in lally[key]['native']])
            dmin = float(np.min(np.abs(cent - c0)))
            row['n_native_peaks'] = len(lally[key]['native'])
            row['min_dist_to_native_peak_center'] = round(dmin, 1)
            row['near_native_peak'] = bool(dmin <= PEAK_WIN)
        else:
            row['near_native_peak'] = None
        # Galagan WM score in site window
        try:
            wm = jlg.load_wm(otf.lower())
            smax = float(wm.max(axis=0).sum())
            sub = g_int[a:b]; subrc = j1.revcomp_int(sub)
            row['galagan_s01'] = round(float(max(jlg.scores_all(sub, wm).max(),
                                                 jlg.scores_all(subrc, wm).max()) / smax), 3)
        except Exception:
            row['galagan_s01'] = None
        hit = [x for x in prod_ec if (x['name'] or '').lower() == otf.lower()]
        if hit:
            pwm = hit[0]['pwm']
            pwm = np.array([pwm['A'], pwm['C'], pwm['G'], pwm['T']], dtype=float)
            smax = float(pwm.max(axis=0).sum())
            sub = g_int[a:b]; subrc = j1.revcomp_int(sub)
            row['prodoric_s01'] = round(float(max(jlg.scores_all(sub, pwm).max(),
                                                   jlg.scores_all(subrc, pwm).max()) / smax), 3)
        else:
            row['prodoric_s01'] = None
        bli_rows.append(row)

    # ---------- verdict assembly ----------
    res = {
        'probe': '占位层 J1 独立亲和力口径复核（PRODORIC 矩阵 / TF-RISet PWM / BLI Kd）',
        'date': '2026-12-17',
        'freeze_file': 'j1_indep_proxy_freeze.json', 'freeze_md5': freeze_md5,
        'honesty_note': freeze.get('honesty_note'),
        'frozen_panel': panel,
        'A_PRODORIC': {
            'covered': prod_panel, 'n_covered': len(prod_panel),
            'missing': [t for t in panel if t not in prod_panel],
            'per_tf': prod_tf, 'tests': prod_tests,
            'tests_galagan_same_subset': gal_sub,
            'T3_pooled': T3_prod,
            'proxy_comparison_shared6': cmp,
        },
        'B_TFRISET_PWM': {
            'covered': pwm_panel, 'n_covered': len(pwm_panel),
            'missing': [t for t in panel if t not in pwm_panel],
            'tests': pwm_tests,
            'source': 'j1_lally_same_study_result.json per_tf (1a, frozen)'
        },
        'C_BLI_Kd': {
            'n_genome_sites': len(bli_rows),
            'n_sites_in_strict_panel_tfs': sum(1 for r in bli_rows if r['in_strict_panel']),
            'rows': bli_rows,
            'note': 'panel 内仅 pdhR 3 个参考位点（UlaR 在 Lally 51 体内面板但不在严格面板）；n 过小只作描述'
        }
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('\n=== SUMMARY ===')
    print('PRODORIC tests:', json.dumps(prod_tests, ensure_ascii=False))
    print('Galagan same subset:', json.dumps(gal_sub, ensure_ascii=False))
    print('TF-RISet PWM tests:', json.dumps(pwm_tests, ensure_ascii=False))
    print('PRODORIC T3:', T3_prod)
    print('comparison:', json.dumps(cmp, ensure_ascii=False))
    print('BLI rows (panel):', [r for r in bli_rows if r['in_strict_panel']])
    print('written:', OUT)


if __name__ == '__main__':
    main()
