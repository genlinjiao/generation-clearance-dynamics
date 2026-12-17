#!/usr/bin/env python3
"""lexA 时间序列的阈值无关复核: 用 60min 连续覆盖度比较 lost vs retained 位点 (冻结: j1_lexa_continuous_freeze.json).

数据: ENA fastq 前缀 (15/30/60/native) -> bowtie2 比对 (复用 continuous_dose_test.build_track) -> 每百万读数归一 51bp 平滑覆盖度轨.
位点: j1_lexa_timecourse_result.json 的 15min 20 峰, 按 60min 峰 (±200bp) 分 lost(6)/retained(14).
判据: 60min 覆盖度在 lost < retained (one-sided MWU); 见 freeze 的 decision_rule.
"""
import hashlib
import importlib.util
import json
import os
import subprocess

import numpy as np
from scipy import stats as sps

BASE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(BASE, 'j1_lexa_continuous_freeze.json')
OUT = os.path.join(BASE, 'j1_lexa_continuous_result.json')
WORK = '/tmp/occ_lexa'
PART = os.path.join(WORK, 'fq_part')
FQDIR = os.path.join(WORK, 'fq')

LABS = {
    '15': ('SRR29236662', 'GSM8296831_JG-0712_pBAD_lexA_Flag0_ara15mins_filtered_regions.gff.gz'),
    '30': ('SRR29236660', 'GSM8296833_JG-0712_pBAD_lexA_Flag0_ara30mins_filtered_regions.gff.gz'),
    '60': ('SRR29236661', 'GSM8296832_JG-0712_pBAD_lexA_Flag0_ara1hr_filtered_regions.gff.gz'),
    'native': ('SRR29236663', 'GSM8296830_JG-0817_lexA-FLAG_M9glyGlcNac5_filtered_regions.gff.gz'),
}


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


cdt = _load('cdt', 'continuous_dose_test.py')


def prep_fastq(lab):
    os.makedirs(FQDIR, exist_ok=True)
    src = os.path.join(PART, lab + '.part.fastq.gz')
    dst = os.path.join(FQDIR, lab + '.fastq')
    if not (os.path.exists(dst) and os.path.getsize(dst) > 1000):
        subprocess.run('gzip -dc "%s" > "%s" 2>/dev/null || true' % (src, dst), shell=True)
        with open(dst, 'rb') as f:
            n = sum(1 for _ in f)
        keep = (n // 4) * 4
        if keep < n:
            subprocess.run('head -n %d "%s" > "%s.tmp" && mv "%s.tmp" "%s"' % (keep, dst, dst, dst, dst), shell=True)
    with open(dst, 'rb') as f:
        n = sum(1 for _ in f)
    return dst, n // 4


def main():
    frz_md5 = hashlib.md5(open(FREEZE, 'rb').read()).hexdigest()
    G = len(cdt.genome())
    tc = json.load(open(os.path.join(BASE, 'j1_lexa_timecourse_result.json'), encoding='utf-8'))
    pks15 = tc['secondary']['peaks']['15']
    pks60 = tc['secondary']['peaks']['60']
    c60 = np.array([p['center'] for p in pks60], float)
    matched = [bool(np.min(np.abs(c60 - p['center'])) <= 200) for p in pks15]
    lost = [p for p, m in zip(pks15, matched) if not m]
    ret = [p for p, m in zip(pks15, matched) if m]
    print('sites: 15min=%d lost=%d retained=%d' % (len(pks15), len(lost), len(ret)), flush=True)

    tracks = {}
    info = {}
    for lab in ['15', '30', '60', 'native']:
        fq, nreads = prep_fastq(lab)
        gff = os.path.join(BASE, 'vivo_cache', LABS[lab][1])
        s = dict(tf='lexA', conc=lab, rep=0, fq=fq, gff=gff)
        out, inf = cdt.build_track(s, G)
        arr = np.load(out)
        tracks[lab] = arr
        info[lab] = dict(fq_reads=int(nreads), **inf)
        print('track %s: reads=%d mapped=%d frag=%.1f' % (lab, nreads, inf['mapped_reads'], inf['fragment_length']), flush=True)

    def metric(track, pk):
        a = max(0, int(pk['start']) - 1)
        b = min(len(track), int(pk['end']))
        return float(track[a:b].max()) if b > a else 0.0

    def cmp(lab):
        l = np.array([metric(tracks[lab], p) for p in lost], float)
        r = np.array([metric(tracks[lab], p) for p in ret], float)
        m = sps.mannwhitneyu(l, r, alternative='less')
        return {
            'n_lost': int(len(l)), 'n_retained': int(len(r)),
            'median_lost': round(float(np.median(l)), 2), 'median_retained': round(float(np.median(r)), 2),
            'mwu_U': float(m.statistic), 'mwu_p_one_sided_less': float(m.pvalue),
            'lost_values': [round(float(x), 1) for x in np.sort(l)],
            'retained_values': [round(float(x), 1) for x in np.sort(r)],
        }

    prim = cmp('60')
    ml, mr = prim['median_lost'], prim['median_retained']
    if prim['mwu_p_one_sided_less'] < 0.05 and ml < mr:
        verdict = 'SUPPORT'
    elif ml > mr:
        verdict = 'DIRECTION-OPPOSITE'
    elif mr > 0 and abs(ml - mr) / mr < 0.20:
        verdict = 'THRESHOLD-ARTIFACT'
    else:
        verdict = 'NOT-SUPPORTED'
    prim['verdict'] = verdict

    sec = {lab: cmp(lab) for lab in ['30', '15', 'native']}
    # ratio 60/15
    l15 = np.array([metric(tracks['15'], p) for p in lost]); r15 = np.array([metric(tracks['15'], p) for p in ret])
    l60 = np.array([metric(tracks['60'], p) for p in lost]); r60 = np.array([metric(tracks['60'], p) for p in ret])
    ratio_l = (l60 + 1.0) / (l15 + 1.0)
    ratio_r = (r60 + 1.0) / (r15 + 1.0)

    t60 = tracks['60']
    bg = {'median': float(np.median(t60)), 'p75': float(np.percentile(t60, 75)), 'p90': float(np.percentile(t60, 90)), 'p99': float(np.percentile(t60, 99))}
    frac_lost_above_p90 = float(np.mean(l60 > bg['p90']))
    frac_ret_above_p90 = float(np.mean(r60 > bg['p90']))

    res = {
        'title': 'lexA 时间序列阈值无关复核（60min 连续覆盖度 lost vs retained）',
        'date': '2026-12-17', 'freeze': 'j1_lexa_continuous_freeze.json', 'freeze_md5': frz_md5,
        'data': {'reads': {lab: {'srr': LABS[lab][0], 'gsm_gff': LABS[lab][1]} for lab in LABS},
                 'track_info': info, 'genome_len': G},
        'sites': {'n_15min': len(pks15), 'n_lost': len(lost), 'n_retained': len(ret)},
        'primary_H1c': prim,
        'secondary': {'cmp_30': sec['30'], 'cmp_15': sec['15'], 'cmp_native': sec['native'],
                      'ratio_60_over_15': {'median_lost': round(float(np.median(ratio_l)), 3),
                                           'median_retained': round(float(np.median(ratio_r)), 3),
                                           'mwu_p_two_sided': float(sps.mannwhitneyu(ratio_l, ratio_r, alternative='two-sided').pvalue)},
                      'bg_60min_track': bg,
                      'frac_lost_above_p90': frac_lost_above_p90, 'frac_retained_above_p90': frac_ret_above_p90},
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1)[:4000])
    print('written:', OUT)


if __name__ == '__main__':
    main()
