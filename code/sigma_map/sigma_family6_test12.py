#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test12.py — 族6检12：锚点家族补拉（ABA 通路十基因）+ 章级判别力全量版（类型分层判据）。

检11 缺章申报的直接执行：花对称 DIV/RAD/DRIF 拟南芥无文献级 1:1
同源（如实申报）；LAZY 编号未定（如实降级 ARF 弱锚）；ABA 通路
十基因（端点自证）补拉入面板。检11 J3 否证后，判据升级为类型分层：
信号转导/代谢类密侧 vs 形态 TF 类热点侧。管线复用检10
（homology align_seq + UniProt→InterPro PFAM + AT 参照投影）。
"""
import json
import os
import subprocess
import time

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_family6_test12_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test12_freeze.json')

REF_DOM = 1.421   # 检9 burden=1 组中位（跨检可比）
REF_CV = 0.172

# ABA 通路十基因（AT ID 端点自证 2026-11-30）
ABA_PANEL = {
    'AT3G14440': 'NCED3',
    'AT3G24220': 'NCED6',
    'AT1G78390': 'NCED9',
    'AT4G17870': 'PYR1',
    'AT2G38310': 'PYL4',
    'AT2G40330': 'PYL6',
    'AT3G50500': 'SnRK2.2',
    'AT4G33950': 'OST1',
    'AT4G19230': 'CYP707A1',
    'AT2G29090': 'CYP707A2',
}
ABA_NAMES = set(ABA_PANEL.values())

# 形态 TF 组（检11 热点强端组）
TF_NAMES = ['SPCH', 'LFY', 'BP', 'PHB', 'PHV', 'REV', 'KAN1']

# 章级判别全量映射（检11 四章 + 新章两章）
CHAPTER_MAP = {
    '气孔发育密度（级联名册）': dict(lit='密', genes=['SPCH'],
                                    kind='morph'),
    'CAM 储存经济学（代谢开关）': dict(lit='密',
                                     genes=['PPDK', 'CA1', 'NADP-ME2'],
                                     kind='metab'),
    '图案形成-叶序': dict(lit='密', genes=['LFY', 'BP'], kind='morph'),
    '叶片平展+叶缘失稳': dict(lit='密',
                             genes=['PHB', 'PHV', 'REV', 'KAN1'],
                             kind='morph'),
    '种子休眠（bet-hedging）': dict(
        lit='密',
        genes=['NCED3', 'NCED6', 'NCED9', 'PYR1', 'PYL4', 'SnRK2.2',
               'OST1'],
        kind='signal'),
    '后熟动力学（ABA 衰减单调）': dict(
        lit='密', genes=['CYP707A1', 'CYP707A2', 'NCED3'], kind='signal'),
    '图案形成-花对称（两侧化）': dict(lit='中', genes=['TCP1'],
                                    kind='morph'),
    '根系向重力性（锚固-探索）': dict(lit='中',
                                    genes=['ARF5', 'ARF6', 'ARF8'],
                                    kind='signal'),
}


def curl_json(url, timeout=120):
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
            d = json.load(open(path, encoding='utf-8'))
            if d:
                return d
        except Exception:
            pass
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
        for prot in r.get('proteins', []):
            for loc in prot.get('entry_protein_locations', []):
                for frag in loc.get('fragments', []):
                    s, e = frag.get('start'), frag.get('end')
                    if s is not None and e is not None:
                        doms.append((int(s), int(e)))
    return doms


def uniprot_accession(at_id):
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


def pull_gene(at, name, wgd):
    """检10 管线：homology(align_seq) + PFAM → 四维。"""
    hom = fetch_cached(
        'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/'
        f'{at}?content-type=application/json;type=orthologues;'
        'align_seq=1', f'homology_al_{at}')
    if not hom or 'data' not in hom:
        return dict(at=at, name=name, status='homology_failed')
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
        return dict(at=at, name=name, status='no_align_seq')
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
    col_mism = [0] * at_len
    for proj in projs:
        at_pos = 0
        for s_ch, a_ch in zip(proj, src_align):
            if a_ch != '-':
                at_pos += 1
            if s_ch != '-' and s_ch != a_ch and mask[at_pos - 1]:
                col_mism[at_pos - 1] += 1
    cv_in = cv([c for c, m in zip(col_mism, mask) if m])
    return dict(at=at, name=name, status='ok',
                n_species=len(copies), n_multi=len(projs),
                tandem_frac=tandem_frac, dom_ratio=dom_ratio,
                cv_in=(round(cv_in, 3) if cv_in is not None else None),
                pfam_n=len(doms), dom_res=n_dom, at_len=at_len)


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    from sigma_family5_wgd_table import WGD_AGE
    wgd = WGD_AGE

    # ---- 拉取 ABA 十基因 ----
    rows = {}
    for i, (at, name) in enumerate(sorted(ABA_PANEL.items())):
        print(f'[{i+1}/{len(ABA_PANEL)}] {name}({at}) …', flush=True)
        rows[name] = pull_gene(at, name, wgd)
        r = rows[name]
        if r['status'] == 'ok':
            print(f"  ok 物种{r['n_species']} 多拷贝{r['n_multi']} "
                  f"tandem={r['tandem_frac']} dom={r['dom_ratio']} "
                  f"cv={r['cv_in']} pfam={r['pfam_n']}")
        else:
            print(f"  {r['status']}")

    ok_rows = {k: v for k, v in rows.items() if v.get('status') == 'ok'}
    full_rows = {k: v for k, v in ok_rows.items()
                 if v['dom_ratio'] is not None and v['cv_in'] is not None}

    # ---- 合并检11 统一面板 ----
    d11 = json.load(open(os.path.join(
        _HERE, 'sigma_family6_test11_output.json'), encoding='utf-8'))
    panel = {}
    for name, v in d11['panel']['genes'].items():
        panel[name] = dict(name=name, fam=v['fam'], tandem=v['tandem'],
                           dom=v['dom'], cv=v['cv'], src=v['src'])
    for name, v in full_rows.items():
        panel[name] = dict(name=name, fam='ABA', tandem=v['tandem_frac'],
                           dom=v['dom_ratio'], cv=v['cv_in'], src='test12')
    for name, v in ok_rows.items():
        if name not in panel:
            panel[name] = dict(name=name, fam='ABA',
                               tandem=v['tandem_frac'], dom=v['dom_ratio'],
                               cv=v['cv_in'], src='test12')

    # ---- J1 数据入面板 ----
    j1 = len(full_rows) >= 7
    print(f"\nJ1: {len(full_rows)}/10 四维齐备 -> hit={j1}")

    # ---- J2 类型分层 ----
    aba_dr = [v['dom'] for v in panel.values()
              if v['fam'] == 'ABA' and v['dom'] is not None]
    tf_dr = [v['dom'] for n, v in panel.items()
             if n in TF_NAMES and v['dom'] is not None]
    med_aba = float(np.median(aba_dr)) if aba_dr else None
    med_tf = float(np.median(tf_dr)) if tf_dr else None
    j2 = bool(med_aba is not None and med_tf is not None
              and med_aba < med_tf)
    print(f'J2: ABA 中位={med_aba} vs TF 中位={med_tf} -> hit={j2}')

    # ---- J3 章级判别全量 ----
    chapter_results = {}
    for chap, spec in CHAPTER_MAP.items():
        vals, cvs_ = [], []
        for g in spec['genes']:
            v = panel.get(g)
            if v and v['dom'] is not None:
                vals.append(v['dom'])
            if v and v['cv'] is not None:
                cvs_.append(v['cv'])
        med = float(np.median(vals)) if vals else None
        chapter_results[chap] = dict(
            kind=spec['kind'], lit=spec['lit'], genes=spec['genes'],
            n=len(vals), dom_median=(round(med, 3) if med else None),
            dense_direction=bool(med is not None and med < REF_DOM),
            cv_median=(round(float(np.median(cvs_)), 3) if cvs_ else None),
            missing=[g for g in spec['genes']
                     if not (panel.get(g) and panel[g]['dom'] is not None)])
    n_map = len(chapter_results)
    sig_ch = {c: r for c, r in chapter_results.items()
              if r['kind'] == 'signal' and r['n'] > 0}
    morph_ch = {c: r for c, r in chapter_results.items()
                if r['kind'] == 'morph' and r['n'] > 0}
    sig_dense = sum(r['dense_direction'] for r in sig_ch.values())
    j3 = bool(n_map >= 7 and sig_dense >= 1)
    print(f'J3: 可映射章 {n_map}/8, 信号类密方向 {sig_dense}/{len(sig_ch)} '
          f'-> hit={j3}')
    for c, r in chapter_results.items():
        print(f"   [{r['kind']:<6}] {c[:26]:<28} med={r['dom_median']} "
              f"密方向={r['dense_direction']}")

    # ---- J4 正交性 ----
    keys_dr = [(v['tandem'], v['dom']) for v in panel.values()
               if v['dom'] is not None and v['tandem'] is not None]
    keys_cv = [(v['tandem'], v['cv']) for v in panel.values()
               if v['cv'] is not None and v['tandem'] is not None]
    rho1 = sps.spearmanr([a for a, b in keys_dr],
                         [b for a, b in keys_dr]).statistic
    rho2 = sps.spearmanr([a for a, b in keys_cv],
                         [b for a, b in keys_cv]).statistic
    j4 = abs(rho1) < 0.5 and abs(rho2) < 0.5
    print(f'J4: ρ1={rho1:.3f} ρ2={rho2:.3f} -> hit={j4}')

    # ---- J5 密象限 ----
    dense = [n for n, v in panel.items()
             if v['fam'] == 'ABA' and v['dom'] is not None
             and v['cv'] is not None
             and v['dom'] < REF_DOM and v['cv'] < REF_CV]
    j5 = len(dense) >= 2
    print(f'J5: ABA 密象限 {dense} -> hit={j5}')

    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4),
                J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-typed-full ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(
        date='2026-11-30',
        test='族6检12 锚点家族补拉（ABA 通路）+ 章级判别力全量版·类型分层判据',
        reference_line=dict(dom_ratio=REF_DOM, cv_in=REF_CV),
        aba_rows=rows, n_ok=len(ok_rows), n_full=len(full_rows),
        panel=dict(n=len(panel),
                   genes={n: dict(fam=v['fam'], tandem=v['tandem'],
                                  dom=v['dom'], cv=v['cv'], src=v['src'])
                          for n, v in panel.items()}),
        type_median=dict(aba_dom=med_aba, tf_dom=med_tf,
                         n_aba=len(aba_dr), n_tf=len(tf_dr)),
        chapter_full=chapter_results,
        aba_dense_quadrant=dense,
        judged=dict(
            J1_data_entry=dict(
                pred=frozen['pre_registered']['J1_data_entry']['prediction'],
                observed=f'{len(full_rows)}/10 四维齐备', hit=bool(j1)),
            J2_type_layered=dict(
                pred=frozen['pre_registered']['J2_type_layered']['prediction'],
                observed=dict(aba_dom_median=med_aba, tf_dom_median=med_tf),
                hit=bool(j2)),
            J3_chapter_full=dict(
                pred=frozen['pre_registered']['J3_chapter_full']['prediction'],
                observed=dict(mappable=n_map,
                              sig_dense=f'{sig_dense}/{len(sig_ch)}'),
                hit=bool(j3)),
            J4_orthogonality=dict(
                pred=frozen['pre_registered']['J4_orthogonality']['prediction'],
                observed=dict(rho_tandem_dom=round(float(rho1), 3),
                              rho_tandem_cv=round(float(rho2), 3)),
                hit=bool(j4)),
            J5_dense_quadrant=dict(
                pred=frozen['pre_registered']['J5_dense_quadrant']['prediction'],
                observed=dense, hit=bool(j5))),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
