#!/usr/bin/env python3
"""占位层 J1 面板定义敏感性 / 选择偏倚审计 (2026-12-17)
冻结: j1_panel_audit_freeze.json (先于本脚本写入)。
"""
import hashlib
import importlib.util
import itertools
import json
import math
import os

import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_panel_audit_freeze.json')
OUT = os.path.join(BASE, 'j1_panel_audit_result.json')
STRICT = os.path.join(BASE, 'j1_strict_confirm_result.json')
SAME = os.path.join(BASE, 'j1_lally_same_study_result.json')
PRODORIC = os.path.join(BASE, 'prodoric_matrix_list_20261217.json')
THRESH, PEAK_WIN, CUR_WIN = 0.65, 200, 100


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


j1 = _load('j1occ', 'j1_occupancy_vs_affinity.py')
jlg = _load('jlg', 'j1_lally_galagan.py')


def t1t2(panel, recs):
    panel = [t for t in panel if t in recs and recs[t].get('rate') is not None and recs[t].get('conc') is not None]
    if len(panel) < 3:
        return {'n': len(panel), 'panel': panel, 'note': 'too few'}
    c = np.log(np.array([recs[t]['conc'] for t in panel], float))
    r = np.array([recs[t]['rate'] for t in panel], float)
    t1 = sps.spearmanr(c, r)
    out = {'n': len(panel), 'panel': panel,
           'T1_rho': round(float(t1.statistic), 3), 'T1_p_two': float(t1.pvalue),
           'T1_p_one': float(t1.pvalue / 2.0 if t1.statistic > 0 else 1.0 - t1.pvalue / 2.0)}
    med = [recs[t].get('med') for t in panel]
    ok = [i for i, x in enumerate(med) if x is not None]
    if len(ok) >= 3:
        t2 = sps.spearmanr(c[ok], np.array([med[i] for i in ok], float))
        out.update({'T2_rho': round(float(t2.statistic), 3), 'T2_p': float(t2.pvalue), 'n_T2': len(ok)})
    else:
        out.update({'T2_rho': None, 'T2_p': None, 'n_T2': len(ok)})
    return out


def rank_resid(y, X):
    """y, X (2D) -> residual of y on [1, X] in rank space."""
    ry = sps.rankdata(y)
    rx = np.column_stack([sps.rankdata(x) for x in X.T]) if X.ndim == 2 else sps.rankdata(X)[:, None]
    A = np.column_stack([np.ones(len(ry)), rx])
    beta, *_ = np.linalg.lstsq(A, ry, rcond=None)
    return ry - A @ beta


def partial_spearman(x, y, covars):
    """Spearman partial correlation: Pearson on rank-residuals."""
    xs = np.column_stack([np.asarray(c, float) for c in covars])
    rx = rank_resid(x, xs); ry = rank_resid(y, xs)
    r = sps.pearsonr(rx, ry)
    return round(float(r.statistic), 3), float(r.pvalue)


def main():
    freeze_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    strict = json.load(open(STRICT, encoding='utf-8'))
    same = json.load(open(SAME, encoding='utf-8'))
    G = strict['per_tf_flat_065']
    gal = {t: {'rate': r.get('occupancy_rate'), 'med': r.get('median_aff_occupied'),
               'conc': r.get('conc_integrated')} for t, r in G.items()}

    # ---------- PRODORIC on all 13 Lally∩PRODORIC TFs ----------
    prod_all = json.load(open(PRODORIC, encoding='utf-8'))
    prod_ec = {x['name'].lower(): x for x in prod_all if 'Escherichia coli' in x['organism']['name']}
    curated = j1.load_curated(); cur_lower = {k.lower(): k for k in curated}
    conc = j1.load_abundance('integrated')
    genome = j1.load_genome()
    g_int = np.array([j1.COMP_IDX.get(b, 0) for b in genome], dtype=np.int32)
    rc_int = j1.revcomp_int(g_int)
    lally = jlg.load_lally(); lk = {k.lower(): k for k in lally}
    lally_tfs = sorted(set(x['tf'] for x in json.load(open(os.path.join(BASE, 'vivo_manifest.json'), encoding='utf-8'))))
    prod_covered = [t for t in lally_tfs if t.lower() in prod_ec]
    prod_rec = {}
    for tf in prod_covered:
        x = prod_ec[tf.lower()]
        p = x['pwm']
        wm = np.array([p['A'], p['C'], p['G'], p['T']], dtype=float)
        smax = float(wm.max(axis=0).sum())
        best = np.maximum(jlg.scores_all(g_int, wm), jlg.scores_all(rc_int, wm)[::-1])
        mpos = np.where(best >= THRESH * smax)[0]
        cname = cur_lower.get(tf.lower())
        mask = np.zeros(len(best), dtype=bool)
        if cname:
            for _, cl, cr in curated[cname]:
                mask[max(0, cl - CUR_WIN): min(len(mask), cr + CUR_WIN + 1)] = True
        inwin = mask[mpos]
        peaks = lally[lk[tf.lower()]]['native'] if tf.lower() in lk else []
        rate = med = None
        if peaks and len(mpos):
            cent = np.array([(q['start'] + q['end']) / 2.0 for q in peaks])
            d, _ = cKDTree(cent.reshape(-1, 1)).query(mpos.reshape(-1, 1).astype(float))
            near = d <= PEAK_WIN
            n_occ = int(near.sum())
            rate = round(n_occ / max(1, len(mpos)), 6)
            s01 = np.minimum(1.0, best[mpos] / smax)
            if n_occ:
                med = round(float(np.median(s01[near])), 3)
        prod_rec[tf] = {'rate': rate, 'med': med, 'conc': conc.get(tf.lower()),
                        'mx': x['mx'], 'n_matches': int(len(mpos)),
                        'gate': (round(jlg.rank_auc(best[mpos][inwin], best[mpos][~inwin]), 3)
                                 if inwin.any() and (~inwin).any() else None)}
    print('PRODORIC covered', len(prod_covered), prod_covered, flush=True)

    # ---------- TF-RISet PWM records ----------
    stf = same['per_tf']
    pwm_rec = {t: {'rate': r.get('occupancy_rate'), 'med': r.get('median_aff_occupied'),
                   'conc': r.get('conc_integrated')} for t, r in stf.items()}

    # ---------- panels ----------
    g_all = [t for t in G if G[t].get('gate_auroc_within') is not None
             and G[t].get('conc_integrated') is not None and G[t].get('occupancy_rate') is not None]
    g_m10 = [t for t in g_all if G[t].get('n_matches', 0) >= 10]
    g_gate = [t for t in g_all if G[t]['gate_auroc_within'] >= 0.70 and 10 <= G[t].get('n_matches', 0) <= 50000]
    g_cur = [t for t in G if G[t].get('n_curated_sites', 0) >= 5
             and G[t].get('conc_integrated') is not None and G[t].get('occupancy_rate') is not None]
    strict8 = strict['panel']
    prod_all_p = [t for t in prod_covered if prod_rec[t]['rate'] is not None and prod_rec[t]['conc'] is not None]
    prod_s6 = [t for t in strict8 if t in prod_rec]
    pwm_all = [t for t in pwm_rec if pwm_rec[t].get('rate') is not None and pwm_rec[t].get('conc') is not None]
    pwm_gate = same.get('gate_panel', [])
    pwm_s7 = [t for t in strict8 if t in pwm_rec and pwm_rec[t].get('rate') is not None]

    panels = {
        'galagan_all_defined': t1t2(g_all, gal),
        'galagan_matches_ge10': t1t2(g_m10, gal),
        'galagan_gate_ge070': t1t2(g_gate, gal),
        'galagan_curated_ge5': t1t2(g_cur, gal),
        'strict_panel8': t1t2(strict8, gal),
        'prodoric_all': t1t2(prod_all_p, prod_rec),
        'prodoric_strict6': t1t2(prod_s6, prod_rec),
        'tfriset_all9': t1t2(pwm_all, pwm_rec),
        'tfriset_gate8': t1t2(pwm_gate, pwm_rec),
        'tfriset_strict7': t1t2(pwm_s7, pwm_rec),
    }

    # ---------- funnel ----------
    funnel = [{'step': s, 'n': p['n'], 'T1_rho': p.get('T1_rho'), 'T1_p_two': p.get('T1_p_two'),
               'T2_rho': p.get('T2_rho'), 'T2_p': p.get('T2_p'), 'n_T2': p.get('n_T2')}
              for s, p in [('all_defined(21)', panels['galagan_all_defined']),
                           ('+matches>=10(16)', panels['galagan_matches_ge10']),
                           ('+gate>=0.70(13)', panels['galagan_gate_070'] if 'galagan_gate_070' in panels else panels['galagan_gate_ge070']),
                           ('+curated>=5(strict8)', panels['strict_panel8'])]]

    # ---------- selection-bias diagnostics ----------
    def gate_stats(panel):
        gate = np.array([G[t]['gate_auroc_within'] for t in panel], float)
        rate = np.array([G[t]['occupancy_rate'] for t in panel], float)
        lc = np.log(np.array([G[t]['conc_integrated'] for t in panel], float))
        ncur = np.array([G[t].get('n_curated_sites', 0) for t in panel], float)
        out = {
            'n': len(panel),
            'gate_vs_rate': dict(zip(['rho', 'p'], map(float, sps.spearmanr(gate, rate)))),
            'gate_vs_lnconc': dict(zip(['rho', 'p'], map(float, sps.spearmanr(gate, lc)))),
            'gate_vs_ncurated': dict(zip(['rho', 'p'], map(float, sps.spearmanr(gate, ncur)))),
            'ncurated_vs_rate': dict(zip(['rho', 'p'], map(float, sps.spearmanr(ncur, rate)))),
        }
        out['partial_lnconc_rate__gate'] = partial_spearman(lc, rate, [gate])
        out['partial_lnconc_rate__ncurated'] = partial_spearman(lc, rate, [ncur])
        out['partial_lnconc_rate__gate_ncurated'] = partial_spearman(lc, rate, [gate, ncur])
        return {k: ({kk: round(float(vv), 3) if kk == 'rho' else round(float(vv), 4) for kk, vv in v.items()}
                    if isinstance(v, dict) else v) for k, v in out.items()}

    bias_16 = gate_stats(g_m10)
    bias_21 = gate_stats(g_all)

    strata = {
        'gate>=0.70_all21_subset(18)': t1t2([t for t in g_all if G[t]['gate_auroc_within'] >= 0.70], gal),
        'gate<0.70_all21_subset(3)': t1t2([t for t in g_all if G[t]['gate_auroc_within'] < 0.70], gal),
        'gate>=0.70_matches>=10(13)': panels['galagan_gate_ge070'],
        'gate<0.70_matches>=10(3)': t1t2([t for t in g_m10 if G[t]['gate_auroc_within'] < 0.70], gal),
        'curated>=5(12)': t1t2(g_cur, gal),
        'curated<5_all21(9)': t1t2([t for t in g_all if G[t].get('n_curated_sites', 0) < 5], gal),
    }

    # ---------- subset resampling ----------
    def subset_dist(panel, k=8):
        rk_c = sps.rankdata(np.log([G[t]['conc_integrated'] for t in panel]))
        rk_r = sps.rankdata([G[t]['occupancy_rate'] for t in panel])
        n = len(panel)
        rhos = []
        for comb in itertools.combinations(range(n), k):
            idx = list(comb)
            x = rk_c[idx]; y = rk_r[idx]
            if np.std(x) == 0 or np.std(y) == 0:
                continue
            rhos.append(float(np.corrcoef(x, y)[0, 1]))
        rhos = np.array(rhos)
        # two-sided p for Spearman with n=k: t = rho*sqrt((k-2)/(1-rho^2))
        with np.errstate(divide='ignore', invalid='ignore'):
            tstat = rhos * np.sqrt((k - 2) / (1 - rhos ** 2))
            pval = 2 * sps.t.sf(np.abs(tstat), df=k - 2)
        return {'n': len(rhos), 'k': k, 'median_rho': round(float(np.median(rhos)), 3),
                'p5_rho': round(float(np.percentile(rhos, 5)), 3),
                'p95_rho': round(float(np.percentile(rhos, 95)), 3),
                'frac_rho_ge_0.671': round(float((rhos >= 0.671).mean()), 4),
                'frac_rho_ge_0.70': round(float((rhos >= 0.70).mean()), 4),
                'frac_p_two_lt_0.05': round(float((pval < 0.05).mean()), 4),
                'percentile_of_0.671': round(float((rhos <= 0.671).mean() * 100), 1)}

    sub_16 = subset_dist(g_m10, 8)
    sub_13 = subset_dist(g_gate, 8)

    # ---------- LOO strict ----------
    loo = []
    for t in strict8:
        pl = [x for x in strict8 if x != t]
        r = t1t2(pl, gal)
        loo.append({'dropped': t, 'n': r['n'], 'T1_rho': r.get('T1_rho'), 'T1_p_two': r.get('T1_p_two')})

    # ---------- verdict ----------
    def sig(p):
        return p.get('T1_p_two') is not None and p['T1_p_two'] < 0.05 and p.get('T1_rho', 0) > 0

    broad = [panels['galagan_all_defined'], panels['galagan_matches_ge10']]
    restricted = [panels[k] for k in ('galagan_gate_ge070', 'strict_panel8', 'prodoric_all',
                                      'prodoric_strict6', 'tfriset_all9', 'tfriset_gate8', 'tfriset_strict7')]
    allp = list(panels.values())

    if all(p.get('T1_rho', 0) > 0 for p in broad) and any(sig(p) for p in broad):
        verdict = 'ROBUST-POSITIVE'
    elif all((p.get('T1_p_two') or 1) >= 0.05 for p in broad) and any(sig(p) for p in restricted):
        verdict = 'PANEL-DEPENDENT'
    elif all((p.get('T1_p_two') or 1) >= 0.05 for p in allp) and all(p.get('T1_rho', 0) > 0 for p in allp):
        verdict = 'WEAK-DIRECTIONAL'
    else:
        verdict = 'NULL-OR-NEGATIVE'

    res = {
        'probe': '占位层 J1 面板定义敏感性 / 选择偏倚审计',
        'date': '2026-12-17',
        'freeze_file': 'j1_panel_audit_freeze.json', 'freeze_md5': freeze_md5,
        'honesty_note': json.load(open(FREEZE, encoding='utf-8')).get('honesty_note'),
        'panels': panels,
        'funnel': funnel,
        'selection_bias': {
            'galagan_matches_ge10': bias_16,
            'galagan_all_defined': bias_21,
            'strata': strata,
        },
        'subset_resampling': {'from_matches_ge10': sub_16, 'from_gate_ge070': sub_13},
        'leave_one_out_strict': loo,
        'verdict': verdict,
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('\n=== PANELS ===')
    for k, v in panels.items():
        print(f"{k:22s} n={v['n']:2d} T1={v.get('T1_rho')} p2={v.get('T1_p_two')} T2={v.get('T2_rho')} n_T2={v.get('n_T2')}")
    print('\n=== FUNNEL ===')
    for f in funnel: print(f)
    print('\n=== BIAS (matches>=10) ===')
    print(json.dumps(bias_16, ensure_ascii=False, indent=1))
    print('\n=== STRATA ===')
    print({k: (v.get('n'), v.get('T1_rho'), v.get('T1_p_two')) for k, v in strata.items()})
    print('\n=== SUBSET RESAMPLING ===')
    print(sub_16); print(sub_13)
    print('LOO:', loo)
    print('\nVERDICT:', verdict)
    print('written:', OUT)


if __name__ == '__main__':
    main()
