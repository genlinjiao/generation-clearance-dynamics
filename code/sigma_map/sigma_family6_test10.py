#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test10.py — 族6检10：CAM 本体基因入多维 D 面板（检7 失配闭合检验）。

检9 多维 D 原型的遗留边界：CAM 本体不在 40 缓存，密锚点判读用
MADS-E 代理。检10 把 CAM 关键酶四家族（PPC1/PPDK/CA1/NADP-ME2，
AT ID 端点双证）经 Compara homology(align_seq)+InterPro PFAM
正式入面板，对照检9 burden=1 组中位（dom_ratio 1.421）。
"""
import json
import os
import subprocess
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_family6_test10_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test10_freeze.json')

# AT ID 端点双证（2026-10-14 lookup/symbol 两端点核验）
CAM_PANEL = {
    'AT1G53310': 'PPC1',      # PEPC 磷酸烯醇式丙酮酸羧化酶
    'AT4G15530': 'PPDK',      # 丙酮酸磷酸双激酶
    'AT3G01500': 'CA1',       # β-碳酸酐酶
    'AT5G11670': 'NADP-ME2',  # NADP-苹果酸酶
}


def curl_json(url, timeout=90):
    p = subprocess.run(['curl', '-s', '-m', str(timeout), '-H',
                        'Content-Type: application/json', url],
                       capture_output=True, text=True, timeout=timeout + 30)
    try:
        return json.loads(p.stdout)
    except Exception:
        return None


def fetch_cached(url, key):
    path = os.path.join(CACHE, key + '.json')
    if os.path.exists(path):
        try:
            return json.load(open(path, encoding='utf-8'))
        except Exception:
            return None
    d = curl_json(url)
    if d:
        json.dump(d, open(path, 'w', encoding='utf-8'),
                  ensure_ascii=False)
    return d


def pfam_domains(accession):
    d = curl_json('https://www.ebi.ac.uk/interpro/api/entry/pfam/'
                  f'protein/uniprot/{accession}')
    doms = []
    for r in (d or {}).get('results', []):
        md = r.get('metadata', {})
        for prot in r.get('proteins', []):
            for loc in prot.get('entry_protein_locations', []):
                for frag in loc.get('fragments', []):
                    s, e = frag.get('start'), frag.get('end')
                    if s is not None and e is not None:
                        doms.append((int(s), int(e)))
    return doms


def uniprot_accession(at_id):
    # 检25 已验证路径：UniProtKB search（AT locus ID + 物种 3702），
    # 避免 xrefs 响应结构歧义
    url = ('https://rest.uniprot.org/uniprotkb/search?query='
           f'gene:{at_id}%20AND%20organism_id:3702'
           '&format=json&fields=accession,protein_name&size=2')
    d = curl_json(url)
    if d and d.get('results'):
        return d['results'][0]['primaryAccession']
    return None


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def cv(vals):
    vals = np.asarray(vals, dtype=float)
    if len(vals) == 0 or vals.mean() == 0:
        return None
    return float(vals.std() / vals.mean())


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    from sigma_family5_wgd_table import WGD_AGE
    wgd = WGD_AGE

    rows = {}
    for i, (at, name) in enumerate(sorted(CAM_PANEL.items())):
        hom = fetch_cached(
            'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/'
            f'{at}?content-type=application/json;type=orthologues;'
            'align_seq=1', f'homology_al_{at}')
        if not hom or 'data' not in hom:
            rows[name] = dict(status='homology_failed')
            continue
        hs = hom['data'][0]['homologies']
        src_align = None
        copies = {}
        projs = []
        for h in hs:
            src_align = src_align or h['source'].get('align_seq', '')
            sp = str(h['target'].get('species', '')).lower()
            copies[sp] = copies.get(sp, 0) + 1
            if h['target'].get('perc_id') is not None:
                projs.append(project_to_at(
                    h['target'].get('align_seq', ''), src_align))
        if not src_align:
            rows[name] = dict(status='no_align_seq')
            continue
        at_len = len(src_align.replace('-', ''))
        tandem = {s: c for s, c in copies.items()
                  if wgd.get(s, 999) > 70 and c >= 2}
        tandem_frac = round(len(tandem) / len(copies), 3) if copies else 0

        acc = uniprot_accession(at)
        time.sleep(0.3)
        doms = pfam_domains(acc) if acc else []
        time.sleep(0.3)
        mask = [False] * at_len
        for s, e in doms:
            for p in range(s, min(e, at_len) + 1):
                mask[p - 1] = True
        mism_in, mism_out = [], []
        for proj in projs:
            at_pos = 0
            for s_ch, a_ch in zip(proj, src_align):
                if a_ch != '-':
                    at_pos += 1
                if s_ch == '-' or s_ch == a_ch:
                    continue
                (mism_in if at_pos <= at_len and mask[at_pos - 1]
                 else mism_out).append(at_pos)
        n_dom = sum(mask)
        rate_in = (len(mism_in) / n_dom) if n_dom >= 50 else None
        rate_out = ((len(mism_out) / (at_len - n_dom))
                    if (at_len - n_dom) >= 50 else None)
        dom_ratio = (round(rate_in / rate_out, 3)
                     if rate_in and rate_out else None)

        # 域内位点变异系数（检27 口径：域内各列 mismatch 数的 CV）
        col_mism = [0] * at_len
        for proj in projs:
            at_pos = 0
            for s_ch, a_ch in zip(proj, src_align):
                if a_ch != '-':
                    at_pos += 1
                if s_ch != '-' and s_ch != a_ch and mask[at_pos - 1]:
                    col_mism[at_pos - 1] += 1
        cv_in = cv([c for c, m in zip(col_mism, mask) if m])

        rows[name] = dict(
            at=at, status='ok', n_species=len(copies), n_multi=len(projs),
            tandem_frac=tandem_frac, dom_ratio=dom_ratio,
            cv_in=(round(cv_in, 3) if cv_in is not None else None),
            pfam_n=len(doms), dom_res=n_dom, at_len=at_len)
        print(f"  {name}({at}): 物种{len(copies)} 多拷贝{len(projs)} "
              f"tandem_frac={tandem_frac} dom_ratio={dom_ratio} "
              f"cv_in={rows[name]['cv_in']} pfam={len(doms)}")

    ok = {k: v for k, v in rows.items() if v.get('status') == 'ok'}
    full = {k: v for k, v in ok.items()
            if v['dom_ratio'] is not None and v['cv_in'] is not None}

    d9 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test9_output.json'), encoding='utf-8'))
    grp = list(d9['burden1_detail'].values())
    grp_dr = float(np.median([g['dom_ratio'] for g in grp]))
    grp_cv = float(np.median([g['cv_in'] for g in grp]))

    # 判定
    j1 = len(full) >= 3
    drs = [v['dom_ratio'] for v in full.values()]
    cvs = [v['cv_in'] for v in full.values()]
    med_dr = float(np.median(drs)) if drs else None
    med_cv = float(np.median(cvs)) if cvs else None
    j2 = bool(med_dr is not None and med_cv is not None
              and med_dr < grp_dr and med_cv < grp_cv)
    in_quad = [k for k, v in full.items()
               if v['dom_ratio'] < grp_dr and v['cv_in'] < grp_cv]
    j3 = bool(full and len(in_quad) >= len(full) / 2)

    n_hit = sum([j1, j2, j3])
    verdict = f'PASS-cam-panel ({n_hit}/3)' if n_hit >= 2 \
        else f'PARTIAL {n_hit}/3'

    out = dict(
        date='2026-10-14',
        test='族6检10 CAM 本体基因入多维 D 面板（检7 失配闭合）',
        panel=CAM_PANEL, rows=rows,
        n_ok=len(ok), n_full=len(full),
        burden1_median=dict(dom_ratio=grp_dr, cv_in=grp_cv,
                            n_grp=len(grp), src='sigma_family6_test9'),
        cam_median=dict(dom_ratio=med_dr, cv_in=med_cv),
        dense_quadrant=in_quad,
        judged=dict(
            J1_data_entry=dict(
                pred=frozen['pre_registered']['J1_data_entry']
                ['prediction'],
                observed=f'{len(full)}/4 四维齐备', hit=bool(j1)),
            J2_dense_side=dict(
                pred=frozen['pre_registered']['J2_dense_side']
                ['prediction'],
                observed=dict(cam_dom_ratio=med_dr, grp_dom_ratio=grp_dr,
                              cam_cv_in=med_cv, grp_cv_in=grp_cv),
                hit=bool(j2)),
            J3_mismatch_closure=dict(
                pred=frozen['pre_registered']['J3_mismatch_closure']
                ['prediction'],
                observed=f'{len(in_quad)}/{len(full)} 落密象限',
                hit=bool(j3))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n检9 组中位: dom_ratio={grp_dr} cv_in={grp_cv}')
    print(f'CAM 中位: dom_ratio={med_dr} cv_in={med_cv}')
    print(f'密象限: {in_quad}')
    print(f'判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
