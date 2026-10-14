#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test34.py — 族1检34：带×基因冷热点结构与基因带宽谱（谱系带编目纵深·三）。

检33 确认了带内结构（谱系聚集），遗留一个更深的问题：谱系带是
"所有家族沿谱系均匀扩张的背景"，还是"家族×谱系的特异组合结构"？
本检对检33 的家族×带矩阵做三判定（纯本地重分析，零新查询）：
①基因带宽非均匀（有的基因只在少数带扩张）
②带内基因集中度高于均匀期望
③基因×带组合存在冷热点结构
"""
import json
import os
from collections import defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
IN33 = os.path.join(_HERE, 'sigma_strata_test33_output.json')
OUT = os.path.join(_HERE, 'sigma_strata_test34_output.json')


def main():
    d33 = json.load(open(IN33, encoding='utf-8'))
    bf = d33['band_family_matrix']
    band_totals = d33['band_totals']

    # 家族×带矩阵转置 + 基因总量
    gene_band = defaultdict(dict)
    gene_total = defaultdict(int)
    for band, fams in bf.items():
        for gene, n in fams.items():
            gene_band[gene][band] = gene_band[gene].get(band, 0) + n
            gene_total[gene] += n
    grand = sum(gene_total.values())

    # ── J1 基因带宽非均匀 ──
    widths = {g: len(bs) for g, bs in gene_band.items()}
    wvals = sorted(widths.values())
    j1 = (max(wvals) - min(wvals)) >= 3
    width_hist = defaultdict(int)
    for w in wvals:
        width_hist[w] += 1

    # ── J2 带内基因集中度 vs 均匀期望 ──
    band_conc = {}
    j2_votes = []
    for band in sorted(band_totals, key=lambda b: -band_totals[b]):
        tot = band_totals[band]
        fams = bf.get(band, {})
        n_active = len(fams)
        if n_active < 4 or tot < 10:
            band_conc[band] = None
            continue
        top3 = sum(sorted(fams.values(), reverse=True)[:3])
        share = top3 / tot
        # 均匀期望 top3 占比 = 3/n_active
        uni = 3 / n_active
        band_conc[band] = dict(top3_share=round(share, 3),
                               uniform_expected=round(uni, 3),
                               excess=round(share - uni, 3),
                               n_active=n_active, total=tot)
        j2_votes.append(share >= uni + 0.10)

    # ── J3 冷热点结构 ──
    hot, cold, judgeable = [], [], 0
    ratios = {}
    for gene, bs in gene_band.items():
        for band, obs in bs.items():
            exp = band_totals[band] * gene_total[gene] / grand
            if exp < 3:
                continue
            judgeable += 1
            r = obs / exp
            ratios[f'{gene}@{band}'] = round(r, 2)
            if r >= 2.0:
                hot.append(f'{gene}@{band} (obs={obs}, exp={exp:.1f})')
            elif r <= 0.5:
                cold.append(f'{gene}@{band} (obs={obs}, exp={exp:.1f})')
    dev_frac = (len(hot) + len(cold)) / judgeable if judgeable else 0
    j3 = judgeable >= 20 and dev_frac >= 0.30

    # ── 描述层：基因浓度谱（specialist vs generalist）──
    conc_idx = {}
    for g, bs in gene_band.items():
        top_band = max(bs, key=bs.get)
        conc_idx[g] = dict(top_band=top_band,
                           top_share=round(bs[top_band] / gene_total[g], 2),
                           width=widths[g])
    specialists = [g for g, c in conc_idx.items() if c['top_share'] >= 0.40]
    generalists = [g for g, c in conc_idx.items() if c['top_share'] <= 0.25]

    n_hit = sum([j1, j2_votes and sum(j2_votes) >= len(j2_votes) * 0.7, j3])
    verdict = (f'PASS-band-genecold ({n_hit}/3)' if n_hit >= 2
               else f'PARTIAL {n_hit}/3')

    out = dict(
        date='2026-10-12',
        test='族1检34 带×基因冷热点结构与基因带宽谱（谱系带编目纵深·三）',
        input='sigma_strata_test33_output.json（纯本地重分析，零新查询）',
        n_pairs=grand, n_genes=len(gene_band), n_bands=len(band_totals),
        J1_gene_width=dict(
            prediction='max-min 带宽≥3（基因带宽非均匀）',
            widths=widths, width_hist=dict(width_hist),
            observed=dict(min=min(wvals), max=max(wvals)), hit=bool(j1)),
        J2_band_concentration=dict(
            prediction='≥70% 可判带 top3 份额超均匀期望 10pp',
            per_band=band_conc,
            votes=f'{sum(j2_votes)}/{len(j2_votes)}',
            hit=bool(j2_votes and sum(j2_votes) >= len(j2_votes) * 0.7)),
        J3_hotcold=dict(
            prediction='可判组合≥20 且 ≥30% 偏离均匀（ratio≥2 热或≤0.5 冷）',
            judgeable=judgeable, n_hot=len(hot), n_cold=len(cold),
            dev_frac=round(dev_frac, 3),
            hot_examples=hot[:8], cold_examples=cold[:8],
            hit=bool(j3)),
        descriptive=dict(
            specialists_ge40=dict(count=len(specialists),
                                  genes=sorted(specialists)[:12]),
            generalists_le25=dict(count=len(generalists),
                                  genes=sorted(generalists)[:12]),
            conc_index=conc_idx),
        verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    print(f'对={grand} 基因={len(gene_band)} 带={len(band_totals)}')
    print(f'J1 基因带宽: min={min(wvals)} max={max(wvals)} 命中={j1}')
    print(f'J2 带内集中: {sum(j2_votes)}/{len(j2_votes)} 带超均匀+10pp')
    print(f'J3 冷热点: 可判={judgeable} 热={len(hot)} 冷={len(cold)} '
          f'偏离率={dev_frac:.1%} 命中={j3}')
    print(f'描述: specialist(顶带≥40%)={len(specialists)} '
          f'generalist(顶带≤25%)={len(generalists)}')
    print(f'判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
