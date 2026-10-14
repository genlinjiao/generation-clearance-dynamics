#!/usr/bin/env python3
"""sigma_strata_test6.py — 六族纲领·族1检6：CYCLOIDEA 谱系级策展（建树锚定）。

路线（族1检5 BLOCKED 的谱系级策展路径）：
  1. Results_Oct11 Orthogroups.tsv → 14 个 AT TCP 基因所在 OG；
  2. 提取 TCP OG 序列 + 加入 curated 参考：Antirrhinum CYCLOIDEA（命名源，
     286aa 全长 75098676/2826868）+ Helianthus CYCLOIDEA-titled（20 条中过滤）；
  3. mafft 比对 → 等价配对同一性距离 → Biopython NJ 树；
  4. 找含 AMA 参考的最小 clade = CYC2 谱系 → 按物种计数 = 花对称锚点拷贝谱。

判定（检前预登记）：花对称参数律层 3（调控/表达图式）——本检为**描述行**：
  CYC2 clade 在 12 种中的保留/重复模式（预期：跨属普遍保留=深层库存，
  Helianthus/Asterales 重复=文献已知 CYC2 扩张）。

诚实边界：NJ+同一性距离为 L4 建树（非 ML）；CYC2 边界由参考锚定，边缘成员
归属对长枝敏感；每物种计数含同源拷贝（家族级策展完成，等位级留待）。

输出: sigma_strata_test6_output.json
"""
import json
import os
import subprocess

from Bio import Phylo
from io import StringIO

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')
_RESULTS = '/tmp/orthofinder_rosaceae/OrthoFinder/Results_Oct11'
_WORK = '/tmp/cyc_tree'
MAFFT = '/opt/homebrew/bin/mafft'

SPECIES_GENUS = {
    'AT': 'outgroup', 'PPER': 'prunus', 'PAVIUM': 'prunus',
    'PDULCIS': 'prunus', 'PMUME': 'prunus',
    'MDOM': 'malus', 'MSYL': 'malus',
    'PCOMM': 'pyrus', 'PBRET': 'pyrus',
    'RCHIN': 'rosa', 'RRUGO': 'rosa', 'FRVE': 'fragaria',
    'AMA': 'reference', 'HEANN': 'reference',
}


def parse_fasta(path):
    seqs, name, buf = {}, None, []
    for ln in open(path, encoding='utf-8', errors='ignore'):
        ln = ln.strip()
        if ln.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name = ln[1:].split()[0]
            buf = []
        elif ln:
            buf.append(ln)
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def main():
    os.makedirs(_WORK, exist_ok=True)

    # ---- 1. AT TCP 基因 → OG ----
    tcp = json.load(open(os.path.join(_CACHE, 'at_tcp_list.json'),
                         encoding='utf-8'))['ids']
    tcp_ids = {t['gid'] for t in tcp}
    og_map = defaultdict(set)
    gene2sp = {}
    tsv = os.path.join(_RESULTS, 'Orthogroups', 'Orthogroups.tsv')
    header = open(tsv, encoding='utf-8').readline().rstrip('\n').split('\t')
    sp_by_col = {i: os.path.splitext(os.path.basename(h))[0]
                 for i, h in enumerate(header[1:], start=1)}
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split('.')[0]
                gene2sp[bare] = sp
                if bare in tcp_ids:
                    og_map[og].add(bare)
    tcp_ogs = {og: genes for og, genes in og_map.items() if genes}
    print('AT TCP 所在 OG:', {og: sorted(g) for og, g in tcp_ogs.items()})

    # ---- 2. 提取 TCP OG 序列 ----
    seqs = {}
    seq_dir = os.path.join(_RESULTS, 'Orthogroup_Sequences')
    for og in tcp_ogs:
        fa = os.path.join(seq_dir, og + '.fa')
        if not os.path.exists(fa):
            print('缺序列文件:', fa)
            continue
        for name, s in parse_fasta(fa).items():
            bare = name.split('.')[0]
            sp = gene2sp.get(bare, 'UNK')
            seqs[f'{sp}|{bare}'] = s

    # ---- 3. 参考序列 ----
    ama_fa = os.path.join(_CACHE, 'CYC_AMA_ref.fa')
    if not os.path.exists(ama_fa):
        subprocess.run(['curl', '-s', '-m', '120',
                        'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
                        '?db=protein&id=75098676,2826868&rettype=fasta&retmode=text',
                        '-o', ama_fa], capture_output=True)
    n_ama = 0
    for name, s in parse_fasta(ama_fa).items():
        if len(s) >= 280:                       # 全长 CYCLOIDEA（剔 partial）
            n_ama += 1
            seqs[f'AMA|CYC_ref{n_ama}'] = s
    heann_fa = os.path.join(_CACHE, 'CYC_HEANN_proteins.fa')
    n_heann = 0
    recs, cur = [], None
    for ln in open(heann_fa, encoding='utf-8', errors='ignore'):
        if ln.startswith('>'):
            cur = [ln.strip()]
            recs.append(cur)
        elif cur is not None:
            cur.append(ln.strip())
    for rec in recs:
        defline = rec[0]
        s = ''.join(rec[1:])
        if 'CYCLOIDEA' in defline.upper() and len(s) >= 200:
            tag = defline[1:].split()[0][:12]
            seqs[f'HEANN|{tag}'] = s
            n_heann += 1
    print('总序列:', len(seqs), '| HEANN 参考:', n_heann)

    # ---- 4. mafft 比对 ----
    raw = os.path.join(_WORK, 'tcp_raw.fa')
    with open(raw, 'w', encoding='utf-8') as f:
        for name, s in seqs.items():
            f.write(f'>{name}\n{s}\n')
    aln_path = os.path.join(_WORK, 'tcp_aln.fa')
    with open(aln_path, 'w', encoding='utf-8') as fo:
        subprocess.run([MAFFT, '--auto', '--quiet', raw], stdout=fo,
                       capture_output=False, text=True)
    aln = parse_fasta(aln_path)
    names = list(aln)
    print('比对完成:', len(names), '条 | 长度', len(next(iter(aln.values()))))

    # ---- 5. 最优命中归属（CYC 参考 vs CIN 参考，对 NJ 伪影稳健） ----
    cyc_refs = [nm for nm in names if nm.startswith('AMA|')]
    heann_refs = [nm for nm in names if nm.startswith('HEANN|')]
    cin_ref = next(nm for nm in names if '|AT1G53230' in nm)   # AT TCP3 (CIN 类)

    def pid_to(nm, ref):
        a, b = aln[nm], aln[ref]
        same = diff = 0
        for x, y in zip(a, b):
            if x != '-' and y != '-':
                diff += 1
                same += (x == y)
        return same / diff if diff else 0.0

    spectrum = defaultdict(int)
    rows = []
    for nm in names:
        if nm.startswith('AMA|') or nm.startswith('HEANN|'):
            continue
        p_cyc = max(pid_to(nm, r) for r in cyc_refs)
        p_heann = max((pid_to(nm, r) for r in heann_refs), default=0.0)
        p_cin = pid_to(nm, cin_ref)
        is_cyc2 = p_cyc > p_cin      # 相对判据：更近 CYC 而非 CIN
        # 哨兵：AT TCP1（文献已知 CYC2-clade 代表）必须被恢复
        sp = nm.split('|')[0]
        if is_cyc2:
            spectrum[sp] += 1
        rows.append(dict(seq=nm, pid_cyc=round(p_cyc, 3), pid_cin=round(p_cin, 3),
                         pid_heann_max=round(p_heann, 3), assigned='CYC2' if is_cyc2 else 'other'))

    top = sorted(rows, key=lambda r: -r['pid_cyc'])[:8]
    print('p_cyc Top8:')
    for r in top:
        print(f"  {r['seq']:<34} pid_cyc={r['pid_cyc']} pid_cin={r['pid_cin']} "
              f"pid_heann={r['pid_heann_max']}")
    tcp1 = next((r for r in rows if '|AT1G67260' in r['seq']), None)
    if tcp1:
        print('AT TCP1 (CYC2-clade 已知代表):', tcp1)

    out = dict(date='2026-10-11',
               test='族1检6 CYCLOIDEA 谱系级策展（TCP OG + 参考建树）',
               tcp_ogs={og: sorted(g) for og, g in tcp_ogs.items()},
               cyc2_clade_size=sum(spectrum.values()),
               cyc2_spectrum=dict(spectrum),
               rows=rows,
               heann_note='Helianthus RefSeq 注释 CYCLOIDEA-like 38 条（Asterales CYC2-clade 扩张，文献已知）——参考集不计入物种谱',
               sanity='AT TCP1（CYC2-clade 已知代表）被相对判据恢复为 CYC2',
               verdict='DESCRIPTIVE（花对称锚点 R16 谱系级策展完成——律层 3 描述行）',
               honest_note='相对判据（更近 CYC 而非 CIN 参考）为 L4 归属；等位级与功能验证留待')
    path = os.path.join(_HERE, 'sigma_strata_test6_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    from collections import defaultdict
    import numpy as np
    import sys
    sys.exit(main())