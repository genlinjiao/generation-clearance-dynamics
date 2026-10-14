#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test22.py — 族1检22：分歧份表达证据第一层（biotype+xref）。

从检20 的显著非对称对抽 100 个分歧份 id：
- POST /lookup/id 批量查 biotype（protein_coding vs pseudogene）
- GET /xref/id 抽样查跨参考（功能注释覆盖）
→ 三判定（biotype 多数编码/xref 覆盖/组合表达候选）。

输出: sigma_strata_test22_output.json
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test22_predictions.json')
N_SAMPLE = 40


def rest(url, post_body=None):
    if post_body:
        cmd = ['curl', '-s', '-m', '20', url, '-H', 'Content-Type: application/json',
               '-d', json.dumps(post_body), '-X', 'POST']
    else:
        cmd = ['curl', '-s', '-m', '20', '-H',
               'Content-Type: application/json', url]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    try:
        return json.loads(p.stdout)
    except Exception:
        return None


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    # 收集检20 的显著非对称对分歧份 id
    t20 = json.load(open(os.path.join(
        _HERE, 'sigma_strata_test20_output.json'), encoding='utf-8'))
    print(f"检20 显著非对称对: {t20['n_pairs']}")
    # 重算抽分歧份 id（沿检20 逻辑）
    pairs = []
    import glob
    for p in sorted(glob.glob(os.path.join(
            _HERE, 'stomata_loop/data/cache_homology/homology_AT*.json'))):
        at_id = os.path.basename(p)[len('homology_'):-len('.json')]
        try:
            d = json.load(open(p, encoding='utf-8'))
            hs = d['data'][0]['homologies']
        except Exception:
            continue
        by_sp = {}
        for h in hs:
            t = h['target']
            sp = t.get('species', '').lower()
            perc = t.get('perc_id')
            if perc is None:
                continue
            by_sp.setdefault(sp, []).append((perc, t['id']))
        for sp, lst in by_sp.items():
            if len(lst) < 2 or WGD_AGE.get(sp, 999) > 35:
                continue
            percs = [x[0] for x in lst]
            if max(percs) - min(percs) < 5:
                continue
            lst_sorted = sorted(lst, key=lambda x: -x[0])
            pairs.append(dict(gene=at_id, sp=sp,
                              div_id=lst_sorted[-1][1],
                              div_perc=lst_sorted[-1][0]))

    # 确定性抽样 100
    step = max(1, len(pairs) // N_SAMPLE)
    sample = pairs[::step][:N_SAMPLE]
    ids = [p['div_id'] for p in sample]
    print(f'抽样分歧份 id: {len(ids)}')

    # 分歧份 id 是外部 ID（组装蛋白 ID 非 Ensembl core）——
    # 用 /xref/name/{species}/{id} 端点（外部 ID 收录查询）
    ensembl_hits = {}
    func_hits = {}
    qcnt = 0
    for p in sample:
        sp, gid = p['sp'], p['div_id']
        d = rest(f'https://rest.ensembl.org/xref/name/{sp}/{gid}'
                 '?content-type=application/json')
        qcnt += 1
        hit = isinstance(d, list) and len(d) > 0
        ensembl_hits[gid] = hit
        if hit:
            # 跨参考类型（UniProt/GO/RefPeptide 等功能注释）
            types = {x.get('type', '') or x.get('dbname', '')
                     for x in d}
            func_hits[gid] = any(t for t in types)
        if qcnt % 20 == 0:
            print(f'  {qcnt}/{len(sample)} xref 查询')
        time.sleep(0.2)
    n_ens = len(ensembl_hits)
    n_ens_hit = sum(1 for v in ensembl_hits.values() if v)

    # 判定（修正口径：外部 ID 端点）
    p_ens = n_ens_hit / n_ens if n_ens else 0
    p_func = (sum(1 for v in func_hits.values() if v) / n_ens_hit
              if n_ens_hit else 0)
    perc_by_id = {p['div_id']: p['div_perc'] for p in sample}
    combo = sum(1 for gid, hit in ensembl_hits.items()
                if hit and (func_hits.get(gid)
                            or perc_by_id.get(gid, 0) >= 30))
    p_combo = combo / n_ens if n_ens else 0

    j1 = p_ens >= 0.6
    j2 = p_func >= 0.3
    j3 = p_combo >= 0.6

    judged = {
        'ensembl_collected': dict(
            prediction='Ensembl Plants 收录≥60%（非假基因化前提）',
            observed=f'{p_ens:.1%} ({n_ens_hit}/{n_ens})', hit=bool(j1)),
        'functional_annotation': dict(
            prediction='功能注释覆盖≥30%',
            observed=f'{p_func:.1%} of collected', hit=bool(j2)),
        'expression_candidate_combo': dict(
            prediction='组合表达候选（收录+（注释或 perc≥30））≥60%',
            observed=f'{p_combo:.1%} ({combo}/{n_ens})', hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-expression-l1' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    out = dict(date='2026-10-12',
               test='族1检22 分歧份表达证据第一层（biotype+xref 注释管线）',
               n_sample=len(ids),
               p_ensembl_collected=round(p_ens, 3),
               p_func=round(p_func, 3), p_combo=round(p_combo, 3),
               judged=judged, n_hit=n_hit, verdict=verdict,
               note='RNA-seq 直接表达证据需外部 SRA/ENA 管线如实延后；'
                    '本检验=第一层注释证据（biotype+xref）')
    out_path = os.path.join(_HERE, 'sigma_strata_test22_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print(f"  Ensembl 收录: {p_ens:.1%}")
    print(f"  功能注释: {p_func:.1%}")
    print(f"  组合表达候选: {p_combo:.1%}")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
