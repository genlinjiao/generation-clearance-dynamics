#!/usr/bin/env python3
"""gate 定版 + 确认性重算 + 稳健性/复现 (2026-12-17)

冻结文件: j1_strict_freeze.json（先于本脚本写入）
冻结规则:
  panel = n_curated_sites >= 5 且 gate_auroc_within >= 0.70 (阈值 0.65 x smax) 且
          10 <= n_matches <= 50000 且 conc_integrated 可得 且 occupancy_rate 有定义
  T1 = Spearman(ln conc, occupancy_rate) > 0 (双侧 p<0.05 PASS)
  T2 = Spearman(ln conc, median_aff_occupied) < 0
  T3 = 池化 AUROC delta = AUROC(aff+conc 项) - AUROC(aff) >= +0.05
  robustness: LOO / 置换 10000 次 / 阈值扫描 (0.50-0.75 描述性) / Schmidt 浓度敏感度
  replication: Lally inducible 峰（同研究跨条件）；跨研究库核查

与 j1_lally_galagan.py 同一套打分/占位定义的复刻（同函数复用）。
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
FREEZE = os.path.join(BASE, 'j1_strict_freeze.json')
OUT = os.path.join(BASE, 'j1_strict_confirm_result.json')

MIN_CUR = 5
MIN_GATE = 0.70
MIN_MATCHES = 10
MAX_MATCHES = 50000
THRESH = 0.65
PEAK_WIN = 200
CUR_WIN = 100
THRESHOLDS = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75]
N_PERM = 10000
SEED = 20261217


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


j1 = _load('j1occ', 'j1_occupancy_vs_affinity.py')
inv = _load('inv', 'invitro_dose_test.py')
jlg = _load('jlg', 'j1_lally_galagan.py')
jss = _load('jss', 'j1_lally_same_study.py')


def rank_auc(pos, neg):
    return jlg.rank_auc(pos, neg)


def occ_stats(best, smax, mpos, inwin, peaks):
    """给定匹配位置集合 mpos 与峰集 peaks，计算占位摘要。"""
    rec = {}
    if len(peaks) == 0 or len(mpos) == 0:
        return rec
    cent = np.array([(p['start'] + p['end']) / 2.0 for p in peaks])
    d, _ = cKDTree(cent.reshape(-1, 1)).query(mpos.reshape(-1, 1).astype(float), k=1)
    near = d <= PEAK_WIN
    n_occ = int(near.sum())
    unocc = (~near) & (~inwin)
    rec['n_occupied'] = n_occ
    rec['n_unoccupied'] = int(unocc.sum())
    rec['occupancy_rate'] = round(n_occ / max(1, len(mpos)), 5)
    rec['occupancy_rate_clean'] = round(n_occ / max(1, n_occ + int(unocc.sum())), 5)
    s01 = np.minimum(1.0, best[mpos] / smax)
    if n_occ:
        rec['median_aff_occupied'] = round(float(np.median(s01[near])), 3)
    rec['auroc_occ_vs_unocc_affinity'] = (round(rank_auc(s01[near], s01[unocc]), 3)
                                          if n_occ and unocc.any() else None)
    return rec, s01, near, unocc


def main():
    freeze = json.load(open(FREEZE, encoding='utf-8'))
    freeze_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()

    curated = j1.load_curated()
    cur_lower = {k.lower(): k for k in curated}
    conc_int = j1.load_abundance('integrated')
    schmidt, schmidt_conds = jss.load_schmidt()
    schmidt_lower = {k.lower(): k for k in schmidt}
    genome = j1.load_genome()
    g_int = np.array([j1.COMP_IDX.get(b, 0) for b in genome], dtype=np.int32)
    rc_int = j1.revcomp_int(g_int)
    lally = jlg.load_lally()
    tfs = sorted(lally)

    per_tf = {}
    pool_data = {}   # tf -> dict(s01, near, unocc) at 0.65
    for tf in tfs:
        wm = jlg.load_wm(tf)
        smax = float(wm.max(axis=0).sum())
        fwd = jlg.scores_all(g_int, wm)
        rev = jlg.scores_all(rc_int, wm)
        best = np.maximum(fwd, rev[::-1])
        cname = cur_lower.get(tf.lower())
        sites = curated[cname] if cname else []
        n_cur = len(sites)
        mask = np.zeros(len(best), dtype=bool)
        for _, cl, cr in sites:
            mask[max(0, cl - CUR_WIN): min(len(mask), cr + CUR_WIN + 1)] = True

        rec = {'tf': tf, 'n_curated_sites': n_cur,
               'n_peaks_native': len(lally[tf]['native']),
               'n_peaks_inducible': len(lally[tf]['inducible']),
               'conc_integrated': conc_int.get(tf.lower())}
        gname = schmidt_lower.get(tf.lower())
        if gname:
            rec['schmidt_glycerol'] = schmidt[gname].get('Glycerol')
            rec['schmidt_glucose'] = schmidt[gname].get('Glucose')
            rec['schmidt_lb'] = schmidt[gname].get('LB')

        by_th = {}
        for th in THRESHOLDS:
            mpos = np.where(best >= th * smax)[0]
            inwin = mask[mpos]
            gate = (rank_auc(best[mpos][inwin], best[mpos][~inwin])
                    if inwin.any() and (~inwin).any() else float('nan'))
            d_th = {'n_matches': int(len(mpos)),
                    'gate_auroc_within': round(gate, 3) if not math.isnan(gate) else None}
            if len(lally[tf]['native']) and len(mpos):
                r = occ_stats(best, smax, mpos, inwin, lally[tf]['native'])
                if r:
                    dd, s01, near, unocc = r
                    d_th.update(dd)
                    if th == THRESH:
                        pool_data[tf] = {'s01': s01, 'near': near, 'unocc': unocc}
            if len(lally[tf]['inducible']) and len(mpos):
                r = occ_stats(best, smax, mpos, inwin, lally[tf]['inducible'])
                if r:
                    dd = r[0]
                    d_th['inducible'] = dd
            by_th[str(th)] = d_th

        # flat fields = threshold 0.65 (primary)
        p = by_th[str(THRESH)]
        rec.update({k: v for k, v in p.items() if k not in ('inducible',)})
        if 'inducible' in p:
            rec['inducible'] = p['inducible']
        rec['by_threshold'] = by_th
        per_tf[tf] = rec
        print(f'{tf:8s} cur={n_cur:3d} m={rec["n_matches"]:6d} gate={rec["gate_auroc_within"]} '
              f'rate={rec.get("occupancy_rate")} conc={rec["conc_integrated"]}', flush=True)

    # ---------- panel ----------
    def eligible_flat(r):
        return (r['n_curated_sites'] >= MIN_CUR
                and r.get('gate_auroc_within') is not None and r['gate_auroc_within'] >= MIN_GATE
                and MIN_MATCHES <= r.get('n_matches', 0) <= MAX_MATCHES
                and r.get('conc_integrated') is not None
                and 'occupancy_rate' in r)

    panel = [t for t in tfs if eligible_flat(per_tf[t])]

    # ---------- tests ----------
    def spearman_with_dir(x, y, expected):
        r = sps.spearmanr(x, y)
        rho = float(r.statistic); p2 = float(r.pvalue)
        return {'rho': round(rho, 3), 'p_two_sided': p2,
                'p_one_sided_pred': (p2 / 2.0 if (rho > 0) == (expected > 0) else 1.0 - p2 / 2.0)}

    c = np.array([per_tf[t]['conc_integrated'] for t in panel], float)
    rate = np.array([per_tf[t]['occupancy_rate'] for t in panel], float)
    med = np.array([per_tf[t].get('median_aff_occupied', np.nan) for t in panel], float)
    lnc = np.log(c)

    T1 = spearman_with_dir(lnc, rate, +1)
    okm = ~np.isnan(med)
    T2 = spearman_with_dir(lnc[okm], med[okm], -1) if okm.sum() >= 3 else {'note': 'n<3'}
    T2['n'] = int(okm.sum())

    # T3 pooled
    def pooled():
        pos_aff, neg_aff, pos_occ, neg_occ = [], [], [], []
        for t in panel:
            if t not in pool_data:
                continue
            d = pool_data[t]
            if not (d['near'].sum() > 0 and d['unocc'].any()):
                continue
            off = math.log(per_tf[t]['conc_integrated']) / 10.0
            pos_aff.append(d['s01'][d['near']]); neg_aff.append(d['s01'][d['unocc']])
            pos_occ.append(d['s01'][d['near']] + off); neg_occ.append(d['s01'][d['unocc']] + off)
        if not pos_aff:
            return None
        a_aff = rank_auc(np.concatenate(pos_aff), np.concatenate(neg_aff))
        a_occ = rank_auc(np.concatenate(pos_occ), np.concatenate(neg_occ))
        return {'auroc_affinity': round(a_aff, 4), 'auroc_affinity_plus_conc': round(a_occ, 4),
                'delta': round(a_occ - a_aff, 4),
                'n_pos': int(sum(map(len, pos_aff))), 'n_neg': int(sum(map(len, neg_aff))),
                'n_tfs_in_pool': len(pos_aff)}

    T3 = pooled()

    # ---------- robustness ----------
    loo = []
    for t in panel:
        idx = [i for i, x in enumerate(panel) if x != t]
        if len(idx) < 3:
            continue
        rr = sps.spearmanr(lnc[idx], rate[idx])
        loo.append({'dropped': t, 'rho': round(float(rr.statistic), 3), 'p': float(rr.pvalue)})

    r_conc = sps.rankdata(lnc)
    r_rate = sps.rankdata(rate)
    rho_obs = float(np.corrcoef(r_conc, r_rate)[0, 1])
    rng = np.random.default_rng(SEED)
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        p_ = rng.permutation(r_conc)
        null[i] = np.corrcoef(p_, r_rate)[0, 1]
    perm = {'n_perm': N_PERM, 'seed': SEED, 'rho_obs': round(rho_obs, 3),
            'p_one_sided': float((null >= rho_obs).mean()),
            'p_two_sided': float((np.abs(null) >= abs(rho_obs)).mean()),
            'null_mean': round(float(null.mean()), 4),
            'null_sd': round(float(null.std(ddof=1)), 4)}

    # threshold sweep (strict rule, recomputed at each threshold; descriptive)
    sweep_strict = {}
    sweep_loose = {}
    for th in THRESHOLDS:
        s = str(th)
        pl_strict, pl_loose = [], []
        for t in tfs:
            b = per_tf[t]['by_threshold'][s]
            g = b.get('gate_auroc_within')
            if g is not None and g >= MIN_GATE and MIN_MATCHES <= b.get('n_matches', 0) <= MAX_MATCHES \
                    and per_tf[t].get('conc_integrated') is not None and 'occupancy_rate' in b:
                pl_loose.append(t)
                if per_tf[t]['n_curated_sites'] >= MIN_CUR and 'occupancy_rate' in b:
                    pl_strict.append(t)

        def ttest(pl):
            if len(pl) < 3:
                return {'n': len(pl)}
            cc = np.log([per_tf[t]['conc_integrated'] for t in pl])
            rr = np.array([per_tf[t]['by_threshold'][s]['occupancy_rate'] for t in pl])
            t1 = sps.spearmanr(cc, rr)
            mm = np.array([per_tf[t]['by_threshold'][s].get('median_aff_occupied', np.nan) for t in pl], float)
            ok = ~np.isnan(mm)
            t2 = sps.spearmanr(cc[ok], mm[ok]) if ok.sum() >= 3 else (float('nan'), float('nan'))
            return {'n': len(pl), 'panel': pl, 'T1_rho': round(float(t1.statistic), 3),
                    'T1_p': float(t1.pvalue), 'T2_rho': round(float(t2[0]), 3), 'T2_p': float(t2[1]),
                    'n_T2': int(ok.sum())}

        sweep_strict[s] = ttest(pl_strict)
        sweep_loose[s] = ttest(pl_loose)

    # Schmidt concentration sensitivity
    def conc_sens(key):
        vals = []
        for t in panel:
            v = per_tf[t].get(key)
            if v is not None and v > 0:
                vals.append((t, v))
        if len(vals) < 3:
            return {'n': len(vals), 'note': 'too few'}
        cc = np.log(np.array([v for _, v in vals]))
        rr = np.array([per_tf[t]['occupancy_rate'] for t, _ in vals])
        t1 = sps.spearmanr(cc, rr)
        mm = np.array([per_tf[t].get('median_aff_occupied', np.nan) for t, _ in vals], float)
        ok = ~np.isnan(mm)
        t2 = sps.spearmanr(cc[ok], mm[ok]) if ok.sum() >= 3 else (float('nan'), float('nan'))
        return {'n': len(vals), 'T1_rho': round(float(t1.statistic), 3), 'T1_p': float(t1.pvalue),
                'T2_rho': round(float(t2[0]), 3), 'T2_p': float(t2[1]), 'n_T2': int(ok.sum()),
                'tfs': [t for t, _ in vals]}

    schmidt_sens = {k: conc_sens(k) for k in ('schmidt_glucose', 'schmidt_glycerol', 'schmidt_lb')}

    # ---------- replication: Lally inducible (same study, cross-condition) ----------
    ind_vals = []
    for t in panel:
        ind = per_tf[t].get('inducible', {})
        if 'occupancy_rate' in ind:
            ind_vals.append((t, ind))
    rep_ind = {}
    if len(ind_vals) >= 3:
        cc = np.log(np.array([per_tf[t]['conc_integrated'] for t, _ in ind_vals]))
        rr = np.array([d['occupancy_rate'] for _, d in ind_vals])
        t1 = sps.spearmanr(cc, rr)
        mm = np.array([d.get('median_aff_occupied', np.nan) for _, d in ind_vals], float)
        ok = ~np.isnan(mm)
        t2 = sps.spearmanr(cc[ok], mm[ok]) if ok.sum() >= 3 else (float('nan'), float('nan'))
        rep_ind = {'n': len(ind_vals), 'T1_rho': round(float(t1.statistic), 3), 'T1_p': float(t1.pvalue),
                   'T2_rho': round(float(t2[0]), 3), 'T2_p': float(t2[1]), 'n_T2': int(ok.sum()),
                   'tfs': [t for t, _ in ind_vals],
                   'per_tf_rate': {t: d['occupancy_rate'] for t, d in ind_vals}}

    res = {
        'probe': '同研究 J1 的 gate 定版 + 确认性重算 + 稳健性/复现',
        'date': '2026-12-17',
        'freeze_file': 'j1_strict_freeze.json',
        'freeze_md5': freeze_md5,
        'honesty_note': freeze.get('honesty_note'),
        'n_tfs': len(tfs),
        'panel': panel,
        'n_panel': len(panel),
        'panel_T1': T1,
        'panel_T2': T2,
        'panel_T3_pooled': T3,
        'robustness': {
            'leave_one_out': loo,
            'loo_min_rho': min((x['rho'] for x in loo), default=None),
            'loo_max_rho': max((x['rho'] for x in loo), default=None),
            'loo_all_positive': all(x['rho'] > 0 for x in loo) if loo else None,
            'permutation': perm,
            'threshold_sweep_strict': sweep_strict,
            'threshold_sweep_loose': sweep_loose,
            'schmidt_concentration_sensitivity': schmidt_sens,
        },
        'replication': {
            'within_study_inductible': rep_ind,
            'cross_study_note': 'RegulonDB 非 GALAGAN 来源（ISHIHAMA 等）对面板 TF 的数据集 getAllPeaksOfDataset 返回空（实测 RHTECOLIBSD00301/00348）；跨研究 ChIP 数据不可得。'
        },
        'per_tf_flat_065': {t: {k: v for k, v in per_tf[t].items() if k != 'by_threshold'} for t in tfs},
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('\npanel:', panel)
    print(json.dumps({k: v for k, v in res.items() if k not in ('per_tf_flat_065',)},
                     ensure_ascii=False, indent=1))
    print('written:', OUT)


if __name__ == '__main__':
    main()
