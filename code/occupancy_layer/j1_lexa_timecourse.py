#!/usr/bin/env python3
"""占位动力学 pilot: lexA 诱导时间序列 (15/30/60 min) 的位点丢失是否按亲和力排序.

冻结: j1_lexa_timecourse_freeze.json (先写后跑).
数据: Lally 2025 GSE268698 的 lexA inducible 时间点 + native (vivo_cache GFF).
亲和力: Galagan WM lexA; 单峰评分 = 峰区间±50bp 内正/负链最大 WM 分数 / smax.
"""
import hashlib
import importlib.util
import json
import os

import numpy as np
from scipy import stats as sps

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_lexa_timecourse_freeze.json')
OUT = os.path.join(BASE, 'j1_lexa_timecourse_result.json')
PEAK_WIN = 200
PAD = 50


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


j1 = _load('j1occ', 'j1_occupancy_vs_affinity.py')
jlg = _load('jlg', 'j1_lally_galagan.py')
inv = _load('inv', 'invitro_dose_test.py')


def load_conds():
    man = json.load(open(os.path.join(BASE, 'vivo_manifest.json'), encoding='utf-8'))
    conds = {}
    for x in man:
        if x.get('tf') != 'lexA':
            continue
        fn = os.path.join(BASE, 'vivo_cache', x['file'])
        peaks = [p for p in inv.load_gff(fn) if not inv.is_artifact((p['start'], p['end']))]
        if x['mode'] == 'native':
            lab = 'native'
        elif '15min' in x['file']:
            lab = '15'
        elif '30min' in x['file']:
            lab = '30'
        elif '1hr' in x['file']:
            lab = '60'
        else:
            lab = x.get('label')
        conds[lab] = {'file': x['file'], 'gsm': x.get('gsm'), 'peaks': peaks}
    return conds


def main():
    frz_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    G = j1.load_genome()
    gi = np.array([j1.COMP_IDX.get(b, 0) for b in G], dtype=np.int32)
    wm = jlg.load_wm('lexa')
    smax = float(wm.max(axis=0).sum())
    conds = load_conds()

    def score_peak(p):
        a = max(0, p['start'] - PAD)
        b = min(len(gi), p['end'] + PAD)
        sub = gi[a:b]
        sr = j1.revcomp_int(sub)
        return float(max(jlg.scores_all(sub, wm).max(), jlg.scores_all(sr, wm).max()) / smax)

    for lab, d in conds.items():
        d['centers'] = np.array([(p['start'] + p['end']) / 2.0 for p in d['peaks']], float)
        d['scores'] = np.array([score_peak(p) for p in d['peaks']], float)

    def matched(lab_a, lab_b):
        """from peaks in lab_a: boolean list whether matched (center within ±200bp) in lab_b."""
        cb = conds[lab_b]['centers']
        if len(cb) == 0:
            return np.zeros(len(conds[lab_a]['centers']), dtype=bool)
        return np.array([np.min(np.abs(cb - c)) <= PEAK_WIN for c in conds[lab_a]['centers']])

    def lost_retained(lab_a, lab_b):
        m = matched(lab_a, lab_b)
        sc = conds[lab_a]['scores']
        return sc[~m], sc[m], m

    # ---- primary: 15min lost vs retained at 60min ----
    lost, ret, m60 = lost_retained('15', '60')
    out_primary = {
        'H1': '15min peaks not detected at 60min have lower affinity than retained ones',
        'n_lost': int(len(lost)), 'n_retained': int(len(ret)),
        'median_lost': round(float(np.median(lost)), 3) if len(lost) else None,
        'median_retained': round(float(np.median(ret)), 3) if len(ret) else None,
        'lost_scores': [round(float(x), 3) for x in np.sort(lost)],
        'retained_scores': [round(float(x), 3) for x in np.sort(ret)],
    }
    if len(lost) >= 3 and len(ret) >= 3:
        r = sps.mannwhitneyu(lost, ret, alternative='less')
        out_primary.update({'mwu_U': float(r.statistic), 'mwu_p_one_sided': float(r.pvalue)})
        if r.pvalue < 0.05:
            verdict = 'SUPPORT'
        elif np.median(lost) > np.median(ret):
            verdict = 'DIRECTION-OPPOSITE'
        else:
            verdict = 'NOT-SUPPORTED'
        out_primary['verdict'] = verdict
    else:
        out_primary['verdict'] = 'NOT-EVALUABLE (n_lost<3 or n_retained<3)'

    # ---- secondary ----
    def cond_summary(lab):
        d = conds[lab]
        return {'n': len(d['peaks']), 'median_score': round(float(np.median(d['scores'])), 3) if len(d['scores']) else None,
                'min_score': round(float(d['scores'].min()), 3) if len(d['scores']) else None,
                'max_score': round(float(d['scores'].max()), 3) if len(d['scores']) else None}

    pairwise = {}
    labs = ['15', '30', '60', 'native']
    for a in labs:
        pairwise[a] = {}
        for b in labs:
            if len(conds[b]['centers']) == 0:
                pairwise[a][b] = 0
                continue
            pairwise[a][b] = int(matched(a, b).sum())

    secondary = {
        'per_condition': {l: cond_summary(l) for l in labs},
        'pairwise_matched_counts_center_200bp': pairwise,
        '15_to_30': (lambda l, r: {'n_lost': int(len(l)), 'n_retained': int(len(r)),
                                    'median_lost': round(float(np.median(l)), 3) if len(l) else None,
                                    'median_retained': round(float(np.median(r)), 3) if len(r) else None,
                                    'mwu_p_one_sided_less': float(sps.mannwhitneyu(l, r, alternative='less').pvalue) if len(l) >= 3 and len(r) >= 3 else None})(*lost_retained('15', '30')[:2]),
        '30_to_60': (lambda l, r: {'n_lost': int(len(l)), 'n_retained': int(len(r)),
                                    'median_lost': round(float(np.median(l)), 3) if len(l) else None,
                                    'median_retained': round(float(np.median(r)), 3) if len(r) else None,
                                    'mwu_p_one_sided_less': float(sps.mannwhitneyu(l, r, alternative='less').pvalue) if len(l) >= 3 and len(r) >= 3 else None})(*lost_retained('30', '60')[:2]),
        'new_peaks_vs_15': {
            '30_not_in_15': int((~matched('30', '15')).sum()),
            '60_not_in_15': int((~matched('60', '15')).sum()),
        },
        'native_vs_15': {
            'native_n': int(len(conds['native']['peaks'])),
            'native_matched_in_15': int(matched('native', '15').sum()),
            'native_median_score': round(float(np.median(conds['native']['scores'])), 3),
        },
        'peaks': {l: [{'start': p['start'], 'end': p['end'], 'center': float((p['start'] + p['end']) / 2.0),
                       'score': round(float(s), 3)} for p, s in zip(conds[l]['peaks'], conds[l]['scores'])]
                  for l in labs},
    }

    res = {
        'title': '占位动力学 pilot：lexA 诱导时间序列（15/30/60 min）位点丢失与亲和力排序',
        'date': '2026-12-17',
        'freeze': 'j1_lexa_timecourse_freeze.json',
        'freeze_md5': frz_md5,
        'data': {'files': {l: {'gsm': conds[l]['gsm'], 'file': conds[l]['file'], 'n_peaks': len(conds[l]['peaks'])} for l in labs},
                 'wm': 'galagan_wm/lexa_WM.csv', 'wm_len': int(wm.shape[1]), 'smax': round(smax, 3)},
        'primary_H1': out_primary,
        'secondary': secondary,
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'secondary'}, ensure_ascii=False, indent=1))
    print('secondary keys:', list(secondary))
    print('15_to_30:', json.dumps(secondary['15_to_30'], ensure_ascii=False))
    print('30_to_60:', json.dumps(secondary['30_to_60'], ensure_ascii=False))
    print('per_condition:', json.dumps(secondary['per_condition'], ensure_ascii=False))
    print('pairwise:', json.dumps(secondary['pairwise_matched_counts_center_200bp'], ensure_ascii=False))
    print('new_peaks_vs_15:', secondary['new_peaks_vs_15'], 'native_vs_15:', secondary['native_vs_15'])
    print('written:', OUT)


if __name__ == '__main__':
    main()
