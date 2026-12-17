#!/usr/bin/env python3
"""lexA 时间序列：位点亲和力 s01 与表观衰减速率 k 的关系（冻结检验）."""
import hashlib
import json
import os

import numpy as np
from scipy import stats as sps

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_lexa_affinity_decay_freeze.json')
OUT = os.path.join(BASE, 'j1_lexa_affinity_decay_result.json')
TC = os.path.join(BASE, 'j1_lexa_timecourse_result.json')
DEC = os.path.join(BASE, 'j1_lexa_decay_result.json')


def partial_spearman(x, y, cov):
    rx, ry, rc = sps.rankdata(x), sps.rankdata(y), sps.rankdata(cov)

    def resid(v, c):
        b = np.polyfit(c, v, 1)
        return v - np.polyval(b, c)

    r = float(np.corrcoef(resid(rx, rc), resid(ry, rc))[0, 1])
    n = len(x)
    t = r * np.sqrt((n - 3) / max(1e-12, 1 - r * r))
    p = float(2 * sps.t.sf(abs(t), n - 3))
    return round(r, 3), p


def main():
    frz_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    tc = json.load(open(TC, encoding='utf-8'))
    dec = json.load(open(DEC, encoding='utf-8'))
    score = {round(p['center'], 1): p['score'] for p in tc['secondary']['peaks']['15']}
    ps = dec['per_site']
    s01 = np.array([score[round(s['center'], 1)] for s in ps], float)
    k = np.array([s['k_per_min'] for s in ps], float)
    c15 = np.array([s['cov15'] for s in ps], float)
    c30 = np.array([s['cov30'] for s in ps], float)
    c60 = np.array([s['cov60'] for s in ps], float)
    cls = [s['class'] for s in ps]
    n = len(ps)

    t1 = sps.spearmanr(s01, k)
    if t1.statistic < 0 and t1.pvalue < 0.05:
        verdict = 'SUPPORT'
    elif t1.statistic > 0 and t1.pvalue < 0.05:
        verdict = 'DIRECTION-OPPOSITE'
    else:
        verdict = 'NULL'
    h1 = {'n': n, 'spearman_rho': round(float(t1.statistic), 3), 'p_two_sided': float(t1.pvalue),
          'predicted_direction': 'negative (high affinity -> slower decay)', 'verdict': verdict}

    pr, pp = partial_spearman(s01, k, np.log(c15))
    h2 = {'partial_spearman_controlling_logcov15': {'rho': pr, 'p': pp},
          'judgement': ('direct-affinity-signal' if (abs(pr) >= 0.3 and pp < 0.05) else 'baseline-coverage-explained')}

    k3060 = -np.log(c60 / c30) / 30.0
    t3 = sps.spearmanr(s01, k3060)
    h3 = {'n': n, 'spearman_rho': round(float(t3.statistic), 3), 'p_two_sided': float(t3.pvalue)}

    lin = sps.linregress(np.log(c15), np.log(c60))
    tcri = sps.t.ppf(0.975, n - 2)
    h4 = {'slope_beta_lnC60_on_lnC15': round(float(lin.slope), 3),
          'beta_95ci': [round(float(lin.slope - tcri * lin.stderr), 3), round(float(lin.slope + tcri * lin.stderr), 3)],
          'intercept': round(float(lin.intercept), 3),
          'r2': round(float(lin.rvalue ** 2), 3), 'p': float(lin.pvalue),
          'note': 'beta=1 表示按比例衰减(同 k); beta<1 表示初始高者比例下降更大'}

    t_desc1 = sps.spearmanr(np.log(c15), k)
    t_desc2 = sps.spearmanr(c15 - c60, s01)
    desc = {'spearman_logcov15_vs_k': {'rho': round(float(t_desc1.statistic), 3), 'p': float(t_desc1.pvalue)},
            'spearman_abs_loss_C15_minus_C60_vs_s01': {'rho': round(float(t_desc2.statistic), 3), 'p': float(t_desc2.pvalue)}}

    rows = [{'center': ps[i]['center'], 'class': cls[i], 's01': round(float(s01[i]), 3),
             'k_per_min': round(float(k[i]), 5), 'cov15': round(float(c15[i]), 2),
             'cov30': round(float(c30[i]), 2), 'cov60': round(float(c60[i]), 2),
             'k3060': round(float(k3060[i]), 5)} for i in range(n)]

    res = {'title': 'lexA 时间序列：位点亲和力与表观衰减速率的关系（冻结检验）',
           'date': '2026-12-17', 'freeze': 'j1_lexa_affinity_decay_freeze.json', 'freeze_md5': frz_md5,
           'H1_primary': h1, 'H2_partial': h2, 'H3_k3060': h3, 'H4_regression_to_common_level': h4,
           'descriptive': desc, 'per_site': rows}
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps({k_: v for k_, v in res.items() if k_ != 'per_site'}, ensure_ascii=False, indent=1))
    print('written:', OUT)


if __name__ == '__main__':
    main()
