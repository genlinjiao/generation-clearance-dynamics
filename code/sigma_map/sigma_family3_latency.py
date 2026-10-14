#!/usr/bin/env python3
"""sigma_family3_latency.py — 六族纲领·族3检1：潜行先行性（蔷薇科 5 属 11 种+AT）。

检前预登记（先于 OrthoFinder 结果；OrthoFinder -og 只到 OG 推断）：

释放面（形态辐射，分类学事实）：蔷薇科果型在属级分化——Prunus=核果 /
Malus,Pyrus=梨果 / Rosa=蔷薇果 / Fragaria=聚合瘦果+花托膨大，5 属 4 综合征。

潜行库存 signature：字典锚点家族 OG 的扩张模式分类（按属中位拷贝数 ≥2 记
"该属升高"）：
  multi_genus   ≥3 属升高 = 属级分化之前的深层库存（潜行先行一致）
  maleae_only   仅 {malus,pyrus} 升高 = 苹果部落特有 WGD 乘客（混杂单列）
  genus_specific 恰 1 属升高 = 属级并发
  no_expansion   0 属升高

判定规则：有扩张（≥1 属升高）的锚点 OG 中，multi_genus 占比 ≥0.5 →
PASS-directional（潜行库存先于属级果型分化）；<0.5 → PARTIAL/未通过。
分层报告：multi_genus 中含非 Maleae 属升高的"强潜行"子类单独计数。

锚点家族（AT ID 检前登记，仅高置信；AP3/AG/FLC/BP 已在检2/3 display 自证）：
  AP3 AT3G54340 / AG AT4G18960 / AP1 AT1G69120 / PI AT5G20240 /
  FUL AT5G60910 / SEP3 AT5G03150 / FLC AT5G10140 /
  STM AT1G62360 / BP AT4G08150 / LFY AT5G61850

诚实边界：
  - 无定年树——用分类层级（属间共享 vs 属特异）作时序代理；
  - Maleae 古多倍体（苹果部落 WGD）是已知混杂——单列 maleae_only 且锚点
    "强潜行"要求非 Maleae 属也升高；
  - 拷贝数为 OG 计数（L4 一阶代理），家族级精查需 HMM。

输出: sigma_family3_latency_output.json
"""
import glob
import json
import os
from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))

SPECIES_GENUS = {
    'AT': 'outgroup', 'PPER': 'prunus', 'PAVIUM': 'prunus',
    'PDULCIS': 'prunus', 'PMUME': 'prunus',
    'MDOM': 'malus', 'MSYL': 'malus',
    'PCOMM': 'pyrus', 'PBRET': 'pyrus',
    'RCHIN': 'rosa', 'RRUGO': 'rosa',
    'FRVE': 'fragaria',
}
GENERA = ['prunus', 'malus', 'pyrus', 'rosa', 'fragaria']
MALEAE = {'malus', 'pyrus'}

ANCHORS = {
    'AP3': 'AT3G54340', 'AG': 'AT4G18960', 'AP1': 'AT1G69120',
    'PI': 'AT5G20240', 'FUL': 'AT5G60910', 'SEP3': 'AT5G03150',
    'FLC': 'AT5G10140', 'STM': 'AT1G62360', 'BP': 'AT4G08150',
    'LFY': 'AT5G61850',
}


def find_results():
    cands = sorted(glob.glob('/tmp/orthofinder_rosaceae/**/Results_*/Orthogroups/Orthogroups.tsv', recursive=True))
    return cands[-1] if cands else None


def parse_tsv(path):
    """Orthogroups.tsv: 首列 OG 名, 其后每列一物种(逗号分隔基因)。"""
    og_copies = {}
    at_gene_og = {}
    with open(path, encoding='utf-8') as f:
        header = f.readline().rstrip('\n').split('\t')
        sp_cols = {i: os.path.splitext(os.path.basename(h))[0]
                   for i, h in enumerate(header[1:], start=1)}
        for ln in f:
            parts = ln.rstrip('\n').split('\t')
            og = parts[0]
            cnt = {}
            for i, cell in enumerate(parts[1:], start=1):
                sp = sp_cols.get(i)
                genes = [g for g in cell.strip().split(', ') if g]
                if genes:
                    cnt[sp] = len(genes)
                    for g in genes:
                        bare = g.split(':')[-1].split('.')[0]
                        at_gene_og.setdefault(bare, og)
            og_copies[og] = cnt
    return og_copies, at_gene_og


def classify(cnt):
    """按属中位拷贝数≥2 记属升高 → 模式分类。"""
    elevated = []
    for g in GENERA:
        sps = [s for s, gen in SPECIES_GENUS.items() if gen == g and s in cnt]
        if not sps:
            continue
        med = sorted(cnt[s] for s in sps)[len(sps) // 2]
        if med >= 2:
            elevated.append(g)
    if len(elevated) >= 3:
        level = 'multi_genus'
    elif elevated and set(elevated) == MALEAE:
        level = 'maleae_only'
    elif len(elevated) == 2:
        level = 'two_genus'
    elif len(elevated) == 1:
        level = 'genus_specific'
    else:
        level = 'no_expansion'
    strong = level == 'multi_genus' and any(g in elevated for g in
                                            ('prunus', 'rosa', 'fragaria'))
    return level, elevated, strong


def main():
    tsv = find_results()
    if not tsv:
        print('OrthoFinder 结果未就绪——稍后重跑本脚本')
        return 1
    og_copies, at_gene_og = parse_tsv(tsv)

    # 全 OG 基线（WGD 混杂基线：maleae_only 占比）
    base = defaultdict(int)
    for og, cnt in og_copies.items():
        level, _, _ = classify(cnt)
        base[level] += 1
    n_all = sum(base.values())

    # 锚点家族
    anchors = []
    for name, at_id in ANCHORS.items():
        og = at_gene_og.get(at_id)
        if not og:
            anchors.append(dict(family=name, note='AT 基因不在任何 OG（未聚类）',
                                level='no_expansion'))
            continue
        cnt = og_copies[og]
        level, elevated, strong = classify(cnt)
        anchors.append(dict(family=name, og=og, level=level,
                            elevated_genera=elevated, strong_latent=strong,
                            copies={s: cnt[s] for s in SPECIES_GENUS if s in cnt}))

    expanded = [a for a in anchors if a['level'] != 'no_expansion']
    n_multi = sum(a['level'] == 'multi_genus' for a in expanded)
    n_strong = sum(a.get('strong_latent') for a in expanded)
    frac_multi = n_multi / len(expanded) if expanded else 0.0

    verdict = ('PASS-directional' if expanded and frac_multi >= 0.5 else
               'PARTIAL' if expanded else 'NO_EXPANSION_OBSERVED')

    out = {
        'date': '2026-10-11',
        'test': '族3检1 潜行先行性（蔷薇科 5 属 11 种+AT，OrthoFinder -og）',
        'release_side': '果型属级分化：Prunus 核果/Malus,Pyrus 梨果/Rosa 蔷薇果/Fragaria 聚合瘦果',
        'all_og_baseline': dict(**base, total=n_all,
                                maleae_only_frac=round(base['maleae_only'] / n_all, 3)),
        'anchors': anchors,
        'summary': dict(expanded=len(expanded),
                        multi_genus=n_multi, strong_latent=n_strong,
                        frac_multi=round(frac_multi, 3)),
        'verdict': verdict,
        'conclusion': ('锚点家族扩张以多属共享为主——潜行库存先于属级果型分化'
                       if verdict.startswith('PASS') else
                       '扩张模式属级并发为主——释放机制不成立或需精化'),
        'honest_note': '无定年树（分类层级作时序代理）；Maleae 古多倍体混杂已单列；OG 计数为 L4 一阶代理',
    }
    path = os.path.join(_HERE, 'sigma_family3_latency_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print('全 OG 基线:', dict(base), '| total', n_all,
          '| maleae_only 占比', round(base['maleae_only'] / n_all, 3))
    print(f"{'家族':<6} {'OG':<12} {'模式':<15} {'升高属':<28} 强潜行")
    for a in anchors:
        print(f"{a['family']:<6} {a.get('og', '-'):<12} {a['level']:<15} "
              f"{','.join(a.get('elevated_genera', [])):<28} {a.get('strong_latent', '-')}")
    print('判定:', verdict, f'({n_multi}/{len(expanded)} multi-genus, 强潜行 {n_strong})')
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
