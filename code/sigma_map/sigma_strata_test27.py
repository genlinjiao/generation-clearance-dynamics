#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test27.py — 族1检27：结构域内位点异质性（PFAM per-gene 纵深）。

问题：检26 确认全长均匀加速后，"均匀"是位点级的吗？
方法：每基因构建 AT 参照列的跨物种 mismatch 计数谱（所有拷贝 vs AT），
按 PFAM 域掩码分域内/域外，对比两者的位点级异质性（CV/完美保守位点
占比）。
"""
import json
import os
import subprocess
import time
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test27_output.json')


def curl_json(url):
    p = subprocess.run(['curl', '-s', '-m', '20',
                        'https://www.ebi.ac.uk/interpro/api/entry/'
                        f'pfam/protein/uniprot/{url}'],
                       capture_output=True, text=True)
    try:
        return json.loads(p.stdout)
    except Exception:
        return None


def pfam_domains(accession):
    d = curl_json(accession)
    domains = []
    for r in (d or {}).get('results', []):
        md = r.get('metadata', {})
        for prot in r.get('proteins', []):
            for loc in prot.get('entry_protein_locations', []):
                for frag in loc.get('fragments', []):
                    s, e = frag.get('start'), frag.get('end')
                    if s is not None and e is not None:
                        domains.append(dict(
                            acc=md.get('accession'),
                            start=int(s), end=int(e)))
    return domains


def read_homology(at_id):
    p = os.path.join(CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def cv(vals):
    vals = np.asarray(vals, dtype=float)
    if len(vals) == 0 or vals.mean() == 0:
        return None
    return float(vals.std() / vals.mean())


def main():
    # PFAM 坐标（检25 已查过，但为独立重跑保留 API 路径；此处用
    # 检25 输出的 acc_of 重建查询）
    acc_of = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test25_output.json'),
        encoding='utf-8'))['acc_of']
    print(f'[1/3] PFAM 坐标（{len(acc_of)} 基因）…')
    pfam_of = {}
    for i, (at, acc) in enumerate(sorted(acc_of.items())):
        doms = pfam_domains(acc)
        if doms:
            pfam_of[at] = doms
        time.sleep(0.1)
        if (i + 1) % 10 == 0:
            print(f'  {i+1}/{len(acc_of)}')
    print(f'  PFAM covered: {len(pfam_of)}')

    ids = sorted({f.split('homology_')[1].split('.')[0]
                  for f in os.listdir(CACHE)
                  if f.startswith('homology_AT') and
                  f.split('homology_')[1].split('.')[0] in pfam_of})

    per_gene = {}
    for at in ids:
        d = read_homology(at)
        if not d:
            continue
        src_align = None
        copies_all = []
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            if t.get('perc_id') is None:
                continue
            copies_all.append(project_to_at(t.get('align_seq', ''),
                                            src_align))
        if not src_align or len(copies_all) < 4:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue

        # 列级 mismatch 计数谱（全部拷贝 vs AT）
        domains = pfam_of[at]
        mask = [False] * at_len
        for x in domains:
            for p in range(x['start'], min(x['end'], at_len) + 1):
                mask[p - 1] = True
        mism = [0] * at_len
        for proj in copies_all:
            at_pos = 0
            for s_ch, a_ch in zip(proj, src_align):
                if a_ch == '-':
                    continue
                at_pos += 1
                if s_ch != '-' and s_ch != a_ch:
                    mism[at_pos - 1] += 1

        in_sites = [mism[i] for i in range(at_len) if mask[i]]
        out_sites = [mism[i] for i in range(at_len) if not mask[i]]
        if len(in_sites) < 30 or len(out_sites) < 30:
            continue
        cv_in = cv(in_sites)
        cv_out = cv(out_sites)
        perf_in = sum(1 for v in in_sites if v == 0) / len(in_sites)
        perf_out = sum(1 for v in out_sites if v == 0) / len(out_sites)
        per_gene[at] = dict(
            n_copies=len(copies_all),
            n_in_sites=len(in_sites), n_out_sites=len(out_sites),
            cv_in=round(cv_in, 3) if cv_in else None,
            cv_out=round(cv_out, 3) if cv_out else None,
            perfect_in=round(perf_in, 3), perfect_out=round(perf_out, 3),
            mean_mism_in=round(float(np.mean(in_sites)), 3),
            mean_mism_out=round(float(np.mean(out_sites)), 3))

    print(f'[2/3] 有效基因（域内外各≥30 位点+拷贝≥4）: {len(per_gene)}')

    cv_in_ok = sum(1 for v in per_gene.values()
                   if v['cv_in'] and v['cv_in'] > 0.5)
    j1 = (cv_in_ok / len(per_gene) >= 0.6) if per_gene else False
    cv_in_gt = sum(1 for v in per_gene.values()
                   if v['cv_in'] and v['cv_out'] and v['cv_in'] > v['cv_out'])
    j2 = (cv_in_gt / len(per_gene) >= 0.6) if per_gene else False
    perf_ok = sum(1 for v in per_gene.values()
                  if v['perfect_in'] >= v['perfect_out'])
    j3 = (perf_ok / len(per_gene) >= 0.6) if per_gene else False

    judged = {
        'domain_cv_heterogeneity': dict(
            prediction='域内 CV>0.5 的基因占比≥60%',
            observed=f'{cv_in_ok}/{len(per_gene)}='
                     f'{cv_in_ok / len(per_gene):.1%}', hit=bool(j1)),
        'domain_cv_gt_out': dict(
            prediction='域内 CV>域外 CV 的基因占比≥60%',
            observed=f'{cv_in_gt}/{len(per_gene)}', hit=bool(j2)),
        'perfect_site_enrichment': dict(
            prediction='域内零mismatch位点占比≥域外的基因≥60%',
            observed=f'{perf_ok}/{len(per_gene)}', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-site-heterogeneity' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} | {str(v['observed'])[:80]}")
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(date='2026-10-12',
               test='族1检27 结构域内位点异质性',
               n_genes=len(per_gene), per_gene=per_gene,
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
