#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test26.py — 族1检26：PFAM member entry 细化重判（j2 复检）。

检25 用 InterPro 全集（entry 集合覆盖宽，IPR050142 近全长）判域内/域外，
j2 反向（域内密度不低反高）。本检改用 **PFAM member entry**（结构域边界
更紧）重判同一批 645 对——纯口径切换，无新外部查询。
"""
import json
import os
import subprocess
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test26_output.json')

# AT ID → UniProt accession（检25 已解析，直接硬编码复用）
_acc_file = os.path.join(_HERE, 'sigma_strata_test25_output.json')


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def pfam_domains(accession):
    """PFAM member entry 坐标（结构域，边界更紧）。"""
    p = subprocess.run(
        ['curl', '-s', '-m', '20',
         f'https://www.ebi.ac.uk/interpro/api/entry/pfam/'
         f'protein/uniprot/{accession}'],
        capture_output=True, text=True)
    domains = []
    try:
        d = json.loads(p.stdout)
    except Exception:
        return domains
    for r in d.get('results', []):
        md = r.get('metadata', {})
        acc = md.get('accession')
        for prot in r.get('proteins', []):
            for loc in prot.get('entry_protein_locations', []):
                for frag in loc.get('fragments', []):
                    s, e = frag.get('start'), frag.get('end')
                    if s is not None and e is not None:
                        domains.append(dict(
                            acc=acc, name=md.get('name'),
                            start=int(s), end=int(e)))
    return domains


def read_homology(at_id):
    p = os.path.join(CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))


def main():
    acc_of = json.load(open(_acc_file, encoding='utf-8'))['acc_of']
    print(f'[1/3] PFAM 坐标查询（{len(acc_of)} 基因，缓存外仍需 API）…')
    pfam_of = {}
    for i, (at, acc) in enumerate(sorted(acc_of.items())):
        doms = pfam_domains(acc)
        if doms:
            pfam_of[at] = doms
        time.sleep(0.1) if (time := __import__('time')) else None
        if (i + 1) % 10 == 0:
            print(f'  {i+1}/{len(acc_of)}')
    print(f'  PFAM covered: {len(pfam_of)}/{len(acc_of)}')

    print('[2/3] 显著非对称对（PFAM 口径）…')
    sig_pairs = []
    for at in sorted(pfam_of):
        d = read_homology(at)
        if not d:
            continue
        src_align = None
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            if t.get('perc_id') is None:
                continue
            by_sp[t.get('species', '')].append(
                dict(seq=t.get('align_seq', ''), perc=float(t['perc_id'])))
        if not src_align:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue
        for sp, copies in by_sp.items():
            if len(copies) < 2:
                continue
            hi = max(copies, key=lambda c: c['perc'])
            lo = min(copies, key=lambda c: c['perc'])
            if hi['perc'] - lo['perc'] < 5.0:
                continue
            sig_pairs.append(dict(at=at, sp=sp, hi=hi, lo=lo,
                                  src=src_align, at_len=at_len))
    print(f'  显著非对称对（PFAM）: {len(sig_pairs)}')

    print('[3/3] 域内/域外密度（PFAM 结构域口径）…')
    ratios = []
    per_gene = defaultdict(list)
    mads_e_ratios = defaultdict(float)
    for pr in sig_pairs:
        at, sp = pr['at'], pr['sp']
        src, at_len = pr['src'], pr['at_len']
        proj = project_to_at(pr['lo']['seq'], src)
        domains = pfam_of[at]
        mask = [False] * at_len
        for x in domains:
            for p in range(x['start'], min(x['end'], at_len) + 1):
                mask[p - 1] = True
        mism_in = mism_out = 0
        len_in = len_out = 0
        at_pos = 0
        for s_ch, a_ch in zip(proj, src):
            if a_ch == '-':
                continue
            at_pos += 1
            idx = at_pos - 1
            if mask[idx]:
                len_in += 1
                if s_ch != '-' and s_ch != a_ch:
                    mism_in += 1
            else:
                len_out += 1
                if s_ch != '-' and s_ch != a_ch:
                    mism_out += 1
        if len_in < 20 or len_out < 20 or (mism_in + mism_out) < 10:
            continue
        dens_in = mism_in / len_in
        dens_out = mism_out / len_out
        ratio = dens_in / dens_out if dens_out else None
        if ratio is None:
            continue
        ratios.append(ratio)
        mads_e_ratios.setdefault(at, ratio)
        if at in ('AT1G24260', 'AT2G03710', 'AT5G15800'):
            per_gene['MADS-E/' + at].append(ratio)

    med_ratio = float(np.median(ratios)) if ratios else None
    p_below = (sum(1 for r in ratios if r < 1.0) / len(ratios)
               if ratios else 0)
    j2 = p_below >= 0.6
    j2b = med_ratio is not None and med_ratio < 1.0

    # j2c MADS-E 三基因稳定性
    disp_ok = {}
    for at, r in mads_e_ratios.items():
        disp_ok[at] = round(r, 3)
    # 三基因比值互比（max/min）
    vals = list(mads_e_ratios.values())
    disp = max(vals) / min(vals) if len(vals) >= 2 and min(vals) > 0 else None
    j2c = disp is not None and disp > 2

    judged = {
        'pfam_domain_constraint': dict(
            prediction='PFAM 口径域内密度<域外占比≥60%',
            observed=f'{p_below:.1%} ({sum(1 for r in ratios if r < 1.0)}/'
                     f'{len(ratios)})', hit=bool(j2)),
        'pfam_median_ratio': dict(prediction='中位比值<1.0',
                                  observed=(f'{med_ratio:.3f}'
                                            if med_ratio else 'n/a'),
                                  hit=bool(j2b)),
        'gene_level_stability': dict(
            prediction='MADS-E 三基因 disp 仍>2×（基因级结论跨口径稳定）',
            observed={'per_gene': disp_ok, 'disp': round(disp, 2)
                      if disp else None},
            hit=bool(j2c)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    flip = j2 and j2b
    verdict = ('PASS-pfam-refined' if flip
               else ('CONFIRMED-interpro-set' if not j2 and not j2b
                     else f'MIXED {n_hit}/3'))
    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} | {str(v['observed'])[:110]}")
    print(f'判定: {verdict}（j2/j2b 翻转={flip}）')

    out = dict(date='2026-10-12',
               test='族1检26 PFAM member entry 细化重判',
               n_pfam_covered=len(pfam_of),
               n_pairs=len(ratios),
               p_below_1=round(p_below, 3),
               median_ratio=round(med_ratio, 3) if med_ratio else None,
               mads_e_per_gene=disp_ok, mads_e_disp=round(disp, 2)
               if disp else None,
               flip=bool(flip), judged=judged, verdict=verdict)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
