#!/usr/bin/env python3
"""sigma_family3_latency_test2.py — 六族纲领·族3检2：先行性定年版。

零新数据：Results_Oct11 OG 表（12 种蔷薇科+AT）+ 族5检2 文献级 WGD 定年表。

判定结构（检前登记）：
  果型综合征（核果/梨果/蔷薇果/聚合瘦果）是属级性状——释放事件发生在属级。
  先行性 = 锚点家族拷贝扩张的**层级**早于属级分化：
    multi_genus（跨 Prunus+Rosa+Fragaria+Maleae ≥3 属升高）
      → 扩张必早于这些属的最近共祖（蔷薇科级，≥ Maleae WGD 35 Mya）
    maleae_only → 早于苹果部落内部分化（梨果起源圈，~35 Mya 层级）
    genus_specific → 与属级分化并发（不计先行）

判定：multi_genus + maleae_only 合计占扩张锚点 ≥ 2/3（即大多数扩张的层级
早于属级果型分化）→ 先行性定年版确认（PASS-dated）。

诚实边界：蔷薇科级属间分化年代用文献级层级（不逐属定年）；OG 计数 L4 代理。

输出: sigma_family3_latency_test2_output.json
"""
import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = '/tmp/orthofinder_rosaceae/OrthoFinder/Results_Oct11'

ANCHORS = {  # 全部为 ledger 已验证 ID（display 自证/NCBI 权威/symbol 双证）
    'AP3': 'AT3G54340', 'AG': 'AT4G18960', 'AP1': 'AT1G69120',
    'PI': 'AT5G20240', 'FUL': 'AT5G60910', 'SEP3': 'AT5G03150',
    'FLC': 'AT5G10140', 'STM': 'AT1G62360', 'BP': 'AT4G08150',
    'LFY': 'AT5G61850',
}

GENUS = {
    'AT': 'outgroup',
    'PPER': 'prunus', 'PAVIUM': 'prunus', 'PDULCIS': 'prunus', 'PMUME': 'prunus',
    'MDOM': 'malus', 'MSYL': 'malus',
    'PCOMM': 'pyrus', 'PBRET': 'pyrus',
    'RCHIN': 'rosa', 'RRUGO': 'rosa',
    'FRVE': 'fragaria',
}


def main():
    tsv = os.path.join(RESULTS, 'Orthogroups', 'Orthogroups.tsv')
    header = open(tsv, encoding='utf-8').readline().rstrip('\n').split('\t')
    sp_by_col = {i: os.path.splitext(os.path.basename(h))[0]
                 for i, h in enumerate(header[1:], start=1)}

    at_gene_og = {}
    og_map = {}
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split(':')[-1].split('.')[0]
                gene2sp = bare
                if sp == 'AT':
                    at_gene_og.setdefault(bare, og)
        # 第二遍找 AT 锚点所属 OG 的完整成员（重新扫一遍行）
    # 重新按 OG 收集（含物种），锚点 OG 只取命中的
    anchor_og = {}
    for ln in open(tsv, encoding='utf-8'):
        parts = ln.rstrip('\n').split('\t')
        og = parts[0]
        genes_by_sp = {}
        for i, cell in enumerate(parts[1:], start=1):
            sp = sp_by_col.get(i, 'UNK')
            for g in cell.strip().split(', '):
                if not g:
                    continue
                bare = g.split(':')[-1].split('.')[0]
                genes_by_sp.setdefault(sp, []).append(bare)
                if sp == 'AT' and bare in ANCHORS.values():
                    anchor_og.setdefault(bare, og)
        if any(og == o for o in anchor_og.values()):
            og_map[og] = genes_by_sp

    # 检1 的扩张模式判定（与 sigma_family3_latency.py 同口径）
    MALEAE = {'malus', 'pyrus'}
    GENUSES = ['prunus', 'malus', 'pyrus', 'rosa', 'fragaria']

    def classify(genes_by_sp):
        elevated = []
        for g in GENUSES:
            cnt = [len(genes_by_sp.get(s, [])) for s in
                   [k for k in genes_by_sp if GENUS.get(k) == g]]
            if not cnt:
                continue
            med = sorted(cnt)[len(cnt) // 2]
            if med >= 2:
                elevated.append(g)
        if len(elevated) >= 3:
            level, tax = 'multi_genus', '蔷薇科级（早于属级分化）'
        elif elevated and set(elevated) == MALEAE:
            level, tax = 'maleae_only', '苹果部落级（Maleae WGD ~35 Mya 层级）'
        elif len(elevated) == 2:
            level, tax = 'two_genus', '两属共享（层级定年不足，记边界）'
        elif len(elevated) == 1:
            level, tax = 'genus_specific', '属级（并发）'
        else:
            level, tax = 'no_expansion', '—'
        return level, tax, elevated

    rows = []
    for a, at_id in ANCHORS.items():
        og = anchor_og.get(at_id)
        if not og:
            rows.append(dict(anchor=a, og=None, level='no_og',
                             conclusion='锚点未成组', precedence='不计'))
            continue
        genes_by_sp = og_map.get(og, {})
        level, tax, elevated = classify(genes_by_sp)
        if level == 'multi_genus':
            prec = '先行确认（科级库存早于属级果型分化）'
        elif level == 'maleae_only':
            prec = '先行确认（部落级库存早于梨果等部落内分化）'
        elif level == 'two_genus':
            prec = '边界（层级定年不足）'
        else:
            prec = '并发（不计先行）'
        rows.append(dict(anchor=a, og=og, level=level, tax_level=tax,
                         elevated=elevated, precedence=prec))

    expanded = [r for r in rows if r['level'] not in ('no_expansion', 'no_og')]
    n_pre = sum(1 for r in expanded if r['precedence'].startswith('先行确认'))
    frac = n_pre / len(expanded) if expanded else 0.0
    verdict = ('PASS-dated' if expanded and frac >= 2/3 else 'PARTIAL')

    out = dict(date='2026-10-11',
               test='族3检2 先行性定年版（OG 层级 × WGD 定年表）',
               rows=rows, expanded_n=len(expanded), precedence_n=n_pre,
               fraction=round(frac, 3), verdict=verdict,
               conclusion=('锚点家族扩张的层级集中在蔷薇科级/苹果部落级——'
                           '均早于属级果型综合征分化：潜行库存先行性在定年轴上确认'
                           if verdict == 'PASS-dated' else '见 rows'),
               honest_note='蔷薇科属间分化用文献级层级代理（未逐属定年）；OG 计数 L4 代理')
    path = os.path.join(_HERE, 'sigma_family3_latency_test2_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'家族':<6} {'OG':<12} {'模式':<16} {'层级判定'}")
    for r in rows:
        print(f"{r['anchor']:<6} {str(r['og']):<12} {r['level']:<16} {r['precedence']}")
    print(f"扩张锚点 {len(expanded)} 个，先行确认 {n_pre}（占比 {frac:.2f}）→ 判定: {verdict}")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
