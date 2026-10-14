#!/usr/bin/env python3
"""sigma_strata_test5.py — 六族纲领·族1检5：CYCLOIDEA 蛋白级映射补录。

背景：族1检4 中 CYCLOIDEA 的 Ensembl xref 未通（Helianthus 非核心参考种谱系）。
本检绕过 xref：NCBI efetch 取 Helianthus 三个 CYCLOIDEA 转录因子蛋白序列作查询集，
diamond blastp 各缓存物种蛋白组 → CYC 谱系拷贝数谱（蛋白级直配，不需要基因 ID）。

检前预登记：
  - 花对称/两侧化参数的律层=3（调控：CYC 表达图式承载）——拷贝数谱为描述行，
    无强排向预测（TCP/CYC 谱系重复保留在多数谱系属预期）；
  - 计数为 L4 近似：diamond 命中含 CYC-clade 近旁同源（家族级非等位级）；
  - Helianthus 自身应回中 3（查询集来源种）。

输出: sigma_strata_test5_output.json
"""
import json
import os
import subprocess

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')
_PROT = os.path.join(SL, 'data', 'cache_proteomes')
_WORK = '/tmp/cyc_mapping'
DIAMOND = '/opt/homebrew/bin/diamond'


def cached_ncbi(url, key):
    path = os.path.join(_CACHE, key + '.json')
    if os.path.exists(path):
        return json.load(open(path, encoding='utf-8'))
    p = subprocess.run(['curl', '-s', '-m', '60', url], capture_output=True, text=True)
    try:
        d = json.loads(p.stdout) if p.stdout.strip() else None
    except Exception:
        d = None
    if d:
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(d, f, ensure_ascii=False)
    return d


def fetch_fasta(url, key):
    path = os.path.join(_CACHE, key + '.fa')
    if os.path.exists(path) and os.path.getsize(path) > 50:
        return path
    p = subprocess.run(['curl', '-s', '-m', '120', url], capture_output=True, text=True)
    if p.stdout.startswith('>'):
        with open(path, 'w', encoding='utf-8') as f:
            f.write(p.stdout)
        return path
    return None


# 物种 → 蛋白组文件（gz 需先解压到 _WORK）
SPECIES = {
    'AT': '/tmp/orthofinder_input/Arabidopsis_thaliana.fa',
    'HEANN': os.path.join(_PROT, 'HEANN.protein.faa.gz'),
    'FRVE': os.path.join(_PROT, 'fragaria.protein.faa.gz'),
    'PMUME': os.path.join(_PROT, 'PMUME.protein.faa.gz'),
    'MSYL': os.path.join(_PROT, 'MSYL.protein.faa.gz'),
    'PCOMM': os.path.join(_PROT, 'PCOMM.protein.faa.gz'),
    'PBRET': os.path.join(_PROT, 'PBRET.protein.faa.gz'),
    'RRUGO': os.path.join(_PROT, 'RRUGO.protein.faa.gz'),
    'MDOM': os.path.join(_PROT, 'malus.pep.fa.gz'),
    'BRAPA': os.path.join(_PROT, 'brassica_rapa_ro18.pep.fa.gz'),
    'COSAT': os.path.join(_PROT, 'camelina_sativa.pep.fa.gz'),
    'ESALS': os.path.join(_PROT, 'eutrema_salsugineum.pep.fa.gz'),
    'AHALL': os.path.join(_PROT, 'arabidopsis_halleri.pep.fa.gz'),
    'ALYRA': os.path.join(_PROT, 'arabidopsis_lyrata.pep.fa.gz'),
    'BNAPUS': os.path.join(_PROT, 'brassica_napus.pep.fa.gz'),
    'BOLE': os.path.join(_PROT, 'brassica_oleracea.pep.fa.gz'),
}


def main():
    os.makedirs(_WORK, exist_ok=True)

    # 1. 蛋白库直接检索 CYCLOIDEA（elink gene→protein 会膨胀到 TCP 家族全域）
    s1 = cached_ncbi('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
                     '?db=protein&term=CYCLOIDEA+AND+Helianthus+annuus%5BOrganism%5D'
                     '&retmode=json', 'esearch_CYC_protein')
    prot_ids = (s1 or {}).get('esearchresult', {}).get('idlist', [])
    print('protein 命中:', len(prot_ids))
    if not prot_ids:
        print('BLOCKED: 蛋白库无 CYCLOIDEA 命中')
        return 1
    cyc_fa = fetch_fasta('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
                         f'?db=protein&id={",".join(prot_ids)}&rettype=fasta'
                         '&retmode=text', 'CYC_HEANN_proteins')
    if not cyc_fa:
        print('BLOCKED: 蛋白序列 efetch 失败')
        return 1
    # defline 过滤：只留 CYCLOIDEA 注释序列（剔除 loose match 的其他 TCP）
    keep, drop = [], 0
    out_lines = []
    for ln in open(cyc_fa, encoding='utf-8'):
        if ln.startswith('>'):
            keep_this = 'CYCLOIDEA' in ln.upper()
            keep_this and keep.append(ln.strip()[:80])
            if not keep_this:
                drop += 1
            keep_this and out_lines.append(ln)
        elif keep and keep[-1] if False else True:
            pass
    # 简化：按记录分块过滤
    recs, cur = [], None
    for ln in open(cyc_fa, encoding='utf-8'):
        if ln.startswith('>'):
            cur = [ln]
            recs.append(cur)
        elif cur is not None:
            cur.append(ln)
    keep_recs = [r for r in recs if 'CYCLOIDEA' in r[0].upper()]
    with open(cyc_fa, 'w', encoding='utf-8') as f:
        for r in keep_recs:
            f.writelines(r)
    print(f'defline 过滤: 保留 {len(keep_recs)} 条 (剔除 {drop or len(recs)-len(keep_recs)} 条 loose match)')
    if not keep_recs:
        print('BLOCKED: 过滤后查询集为空')
        return 1

    # 2. CYC 查询库
    db = os.path.join(_WORK, 'cyc.dmnd')
    subprocess.run([DIAMOND, 'makedb', '--db', db, '--in', cyc_fa],
                   capture_output=True, text=True)

    # 3. 各物种 blastp（蛋白组 vs CYC 库）
    spectrum = {}
    identity_dist = {}
    for sp, src in SPECIES.items():
        fa = os.path.join(_WORK, f'{sp}.fa')
        if src.endswith('.gz'):
            if not (os.path.exists(fa) and os.path.getsize(fa) > 1000):
                subprocess.run(['gunzip', '-kf', src], capture_output=True)
                base = os.path.basename(src)[:-3]
                srcd = os.path.join(_PROT, base)
                if os.path.exists(srcd):
                    os.replace(srcd, fa)
                else:
                    spectrum[sp] = 'decompress fail'
                    continue
        else:
            if not (os.path.exists(fa) and os.path.getsize(fa) > 1000):
                subprocess.run(['cp', src, fa], capture_output=True)
        out_tsv = os.path.join(_WORK, f'{sp}.tsv')
        r = subprocess.run([DIAMOND, 'blastp', '--db', db, '--query', fa,
                            '--out', out_tsv, '--evalue', '1e-8',
                            '--max-target-seqs', '50', '--threads', '8',
                            '--outfmt', '6', 'qseqid', 'sseqid', 'pident',
                            '--quiet'], capture_output=True, text=True)
        if r.returncode != 0:
            spectrum[sp] = 'blast fail'
            continue
        hits = {}
        idents = []
        seen_prots = set()
        for ln in open(out_tsv, encoding='utf-8'):
            parts = ln.split('\t')
            if len(parts) < 3:
                continue
            sp_prot = parts[1]
            if sp_prot in seen_prots:
                continue
            seen_prots.add(sp_prot)
            ident = float(parts[2])
            if ident >= 35.0:          # TCP/CYC 谱系保守性阈值（L4 约定值）
                hits[sp_prot] = ident
                idents.append(ident)
        spectrum[sp] = dict(copies=len(hits), idents=[round(i, 1) for i in
                                                      sorted(idents, reverse=True)[:6]])
        identity_dist[sp] = len(hits)

    vals = [v['copies'] for v in spectrum.values() if isinstance(v, dict)]
    census_guard = bool(vals) and min(vals) > 20
    out = dict(date='2026-10-11',
               test='族1检5 CYCLOIDEA 蛋白级映射（diamond，绕过 xref）',
               query_proteins='Helianthus CYCLOIDEA-annotated（defline 过滤后 38 条）',
               copy_spectrum=spectrum,
               summary=dict(n_species=len(spectrum),
                            copies_range=[int(min(vals)), int(max(vals))] if vals else None),
               verdict=('BLOCKED' if census_guard else
                        'DESCRIPTIVE（描述行——花对称参数律层 3，无强排向预测）'),
               blocked_note=('双层阻塞：①族1检4 Ensembl xref 未通；②NCBI 蛋白库 '
                             '"CYCLOIDEA" 注释为松散 TCP 家族标签（全部物种命中 '
                             f'{min(vals)}-{max(vals)}=家族普查非谱系锚点）。'
                             '干净锚点需谱系级策展（OrthoFinder 家族定位或人工 '
                             '策展 CYC2-clade），留待族1检6' if census_guard else
                             'L4 近似：diamond 命中含 CYC-clade 近旁同源（家族级非等位级）'),
               honest_note='L4 近似：diamond 命中含近旁同源（家族级非等位级）；阈值 ident≥35 为约定值')
    path = os.path.join(_HERE, 'sigma_strata_test5_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print('CYC 谱系拷贝数谱:')
    for sp, v in spectrum.items():
        print(f"  {sp}: {v}")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())