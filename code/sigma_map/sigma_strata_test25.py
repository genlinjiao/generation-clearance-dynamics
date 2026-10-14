#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test25.py — 族1检25：Pfam per-gene 域坐标映射（非对称保留纵深续）。

管线：40 AT 基因 → UniProt REST（gene symbol+taxon 3702）→ accession →
InterPro API（domain 坐标）→ 与缓存 align_seq 参照列合并 → 对显著非对称
对做域内/域外变异密度判别（per-gene 域坐标，检24 证伪亚类平均后的修正）。
"""
import json
import os
import subprocess
import time
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(_HERE, 'stomata_loop', 'data', 'cache_homology')
OUT = os.path.join(_HERE, 'sigma_strata_test25_output.json')

# AT ID → gene symbol（UniProt gene: 查询用）
SYMBOL = {
    'AT1G24260': 'SEP3', 'AT2G03710': 'SEP4', 'AT5G15800': 'SEP1',
    'AT1G69120': 'AP1', 'AT5G20240': 'PI', 'AT3G54340': 'AP3',
    'AT4G18960': 'AG', 'AT1G53230': 'TCP3', 'AT1G67260': 'TCP1',
    'AT1G69690': 'TCP15', 'AT3G15030': 'TCP4', 'AT5G08070': 'TCP17',
    'AT1G30210': 'TCP24', 'AT4G14560': 'IAA1', 'AT5G25890': 'IAA28',
    'AT1G04240': 'IAA14', 'AT1G04250': 'IAA12', 'AT1G30330': 'ARF6',
    'AT5G37020': 'ARF8', 'AT2G33860': 'ARF5', 'AT5G16560': 'KAN1',
    'AT1G32240': 'KAN2', 'AT2G34710': 'PHB', 'AT1G30490': 'PHV',
    'AT5G60690': 'REV', 'AT4G32880': 'ATHB8', 'AT5G53210': 'SPCH',
    'AT3G06120': 'MUTE', 'AT5G61850': 'LFY', 'AT2G17950': 'WUS',
    'AT5G03840': 'TFL1', 'AT2G22540': 'SVP', 'AT2G45660': 'SOC1',
    'AT5G10140': 'FLC', 'AT4G08150': 'BP', 'AT4G36920': 'AP2',
    'AT1G71930': 'VND7', 'AT1G73590': 'PIN1', 'AT3G24140': 'UNK',
}
FAMILY_OF = {
    'AT1G24260': 'MADS-E', 'AT2G03710': 'MADS-E', 'AT5G15800': 'MADS-E',
    'AT1G69120': 'MADS-A', 'AT5G20240': 'MADS-B', 'AT3G54340': 'MADS-B',
    'AT4G18960': 'MADS-C',
    'AT1G53230': 'TCP', 'AT1G67260': 'TCP', 'AT1G69690': 'TCP',
    'AT3G15030': 'TCP', 'AT5G08070': 'TCP', 'AT1G30210': 'TCP',
    'AT4G14560': 'Aux/IAA', 'AT5G25890': 'Aux/IAA',
    'AT1G04240': 'Aux/IAA', 'AT1G04250': 'Aux/IAA',
    'AT1G30330': 'ARF', 'AT5G37020': 'ARF', 'AT2G33860': 'ARF',
    'AT5G16560': 'KAN', 'AT1G32240': 'KAN',
    'AT2G34710': 'HD-ZIP III', 'AT1G30490': 'HD-ZIP III',
    'AT5G60690': 'HD-ZIP III', 'AT4G32880': 'HD-ZIP III',
    'AT5G53210': 'bHLH', 'AT3G06120': 'bHLH',
}


def read_homology(at_id):
    p = os.path.join(CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))


def curl_json(url):
    p = subprocess.run(['curl', '-s', '-m', '20', '-H',
                        'Content-Type: application/json', url],
                       capture_output=True, text=True)
    try:
        return json.loads(p.stdout)
    except Exception:
        return None


def uniprot_accession(at_id):
    url = ('https://rest.uniprot.org/uniprotkb/search?query='
           f'gene:{at_id}%20AND%20organism_id:3702'
           '&format=json&fields=accession,protein_name&size=2')
    d = curl_json(url)
    if d and d.get('results'):
        return d['results'][0]['primaryAccession']
    return None


def interpro_domains(accession):
    domains = []
    for src_db in ('pfam', 'interpro'):
        d = curl_json(f'https://www.ebi.ac.uk/interpro/api/entry/'
                      f'{src_db}/protein/uniprot/{accession}')
        if not d or not d.get('results'):
            continue
        for r in d['results']:
            md = r.get('metadata', {})
            seen = {d0['acc'] for d0 in domains}
            if md.get('accession') in seen:
                continue
            for prot in r.get('proteins', []):
                for loc in prot.get('entry_protein_locations', []):
                    for frag in loc.get('fragments', []):
                        s, e = frag.get('start'), frag.get('end')
                        if s is not None and e is not None:
                            domains.append(dict(
                                acc=md.get('accession'),
                                name=md.get('name'),
                                start=int(s), end=int(e)))
    return domains


def project_to_at(seq, src_seq):
    return ''.join(t if s != '-' else '-'
                   for s, t in zip(src_seq, seq))


def main():
    ids = sorted({f.split('homology_')[1].split('.')[0]
                  for f in os.listdir(CACHE)
                  if f.startswith('homology_AT')})
    print(f'[1/4] UniProt accession 查询（{len(ids)} 基因）…')
    acc_of, dom_of = {}, {}
    for i, at in enumerate(ids):
        sym = SYMBOL.get(at)
        if not sym:
            continue
        acc = uniprot_accession(at)
        if acc:
            acc_of[at] = acc
            dom_of[at] = interpro_domains(acc)
        time.sleep(0.15)
        if (i + 1) % 10 == 0:
            print(f'  {i+1}/{len(ids)}')
    print(f'  covered: {len(dom_of)} 基因有 InterPro domain 坐标')

    print('[2/4] 装载显著非对称对（同检20口径）…')
    sig_pairs = []
    for at in ids:
        d = read_homology(at)
        if not d or at not in dom_of:
            continue
        src_align = None
        by_sp = defaultdict(list)
        for h in d['data'][0]['homologies']:
            src_align = h['source'].get('align_seq', '')
            t = h['target']
            perc = t.get('perc_id')
            if perc is None:
                continue
            by_sp[t.get('species', '')].append(
                dict(seq=t.get('align_seq', ''), perc=float(perc)))
        if not src_align:
            continue
        at_len = len(src_align.replace('-', ''))
        if at_len < 200:
            continue
        for sp, copies in by_sp.items():
            if len(copies) < 2:
                continue
            percs = [c['perc'] for c in copies]
            hi, lo = max(copies, key=lambda c: c['perc']), \
                min(copies, key=lambda c: c['perc'])
            if hi['perc'] - lo['perc'] < 5.0:
                continue  # 仅显著非对称对
            sig_pairs.append(dict(at=at, sp=sp, hi=hi, lo=lo,
                                  src=src_align, at_len=at_len))
    print(f'  显著非对称对（有域坐标）: {len(sig_pairs)}')

    print('[3/4] per-gene 域内/域外密度判别…')
    dom_in_ratio = []   # 每对：域内密度/全蛋白平均密度
    per_gene_ratios = defaultdict(list)
    domain_stats = []
    for pr in sig_pairs:
        at, src, at_len = pr['at'], pr['src'], pr['at_len']
        proj = project_to_at(pr['lo']['seq'], src)
        domains = dom_of[at]
        if not domains:
            continue
        # 域掩码（AT 参照坐标）
        at_pos = 0
        mask = [False] * at_len
        for s_ch, a_ch in zip(proj, src):
            if a_ch == '-':
                continue
            at_pos += 1
        at_pos = 0
        mism = []
        for s_ch, a_ch in zip(proj, src):
            if a_ch == '-':
                continue
            at_pos += 1
            in_dom = any(d0['start'] <= at_pos <= d0['end']
                         for d0 in domains)
            mask[at_pos - 1] = in_dom
            if s_ch != '-' and s_ch != a_ch:
                mism.append((at_pos - 1, in_dom))
        n_in = sum(1 for pos, _ in mism if mask[pos])
        n_out = len(mism) - n_in
        len_in = sum(mask)
        len_out = at_len - len_in
        if len_in < 20 or len_out < 20 or len(mism) < 10:
            continue
        dens_in = n_in / len_in
        dens_out = n_out / len_out
        ratio = dens_in / dens_out if dens_out else None
        if ratio is None:
            continue
        dom_in_ratio.append(ratio)
        fam = FAMILY_OF.get(at, '其他')
        per_gene_ratios[fam + '/' + SYMBOL.get(at, at)].append(ratio)
        domain_stats.append(dict(
            at=at, sp=pr['sp'], n_domains=len(domains),
            domain_list=[d0['acc'] for d0 in domains][:6],
            dens_in=round(dens_in, 4), dens_out=round(dens_out, 4),
            ratio=round(ratio, 3)))
    j2 = (sum(1 for r in dom_in_ratio if r < 1.0) / len(dom_in_ratio)
          if dom_in_ratio else 0) >= 0.6
    med_ratio = float(np.median(dom_in_ratio)) if dom_in_ratio else None

    # j3 基因级差异（同家族跨基因比值差异>2×）
    fam_grouped = defaultdict(list)
    for k, rs in per_gene_ratios.items():
        fam_grouped[k.split('/')[0]].extend(rs)
    fam_disp = {}
    for fam, rs in fam_grouped.items():
        if len(rs) >= 3:
            mx, mn = max(rs), min(rs)
            if mn > 0:
                fam_disp[fam] = dict(max=round(max(rs), 3),
                                     min=round(min(rs), 3),
                                     disp=round(mx / mn, 2))
    j3 = any(v['disp'] > 2 for v in fam_disp.values())

    j1 = len(dom_of) >= 15
    judged = {
        'domain_coverage': dict(prediction='≥15/40 基因有域坐标',
                                observed=f'{len(dom_of)}/{len(ids)}',
                                hit=bool(j1)),
        'domain_constraint': dict(
            prediction='域内密度<域外占比≥60%（per-gene 坐标）',
            observed=(f'{sum(1 for r in dom_in_ratio if r < 1.0)}/'
                      f'{len(dom_in_ratio)}='
                      f'{sum(1 for r in dom_in_ratio if r < 1.0) / len(dom_in_ratio):.1%}'
                      if dom_in_ratio else 'n/a') +
                     f'（中位比值={med_ratio:.3f}）' if med_ratio else 'n/a',
            hit=bool(j2)),
        'gene_level_variation': dict(
            prediction='同家族跨基因比值差异>2×',
            observed=fam_disp, hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = ('PASS-domain-per-gene' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    for k, v in judged.items():
        print(f"  {k}: hit={v['hit']} | {str(v['observed'])[:100]}")
    print(f'判定: {verdict}（命中 {n_hit}/3）')

    out = dict(date='2026-10-12',
               test='族1检25 Pfam per-gene 域坐标映射',
               n_sig_pairs=len(sig_pairs),
               n_genes_with_domains=len(dom_of),
               acc_of=acc_of,
               median_ratio=round(med_ratio, 3) if med_ratio else None,
               per_gene_ratios={k: [round(x, 3) for x in v]
                                for k, v in per_gene_ratios.items()},
               family_dispersion=fam_disp,
               domain_stats=domain_stats[:80],
               judged=judged, verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()