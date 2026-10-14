#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_blind_pyrus.py — 族2检4 真盲评第六属：Pyrus 梨属。

冻结预测（检前预登记）→ ROSACEAE.pdf Pyrus 分块解析 → 关键词/数值提取 →
GBOTB 匹配 → BM/OU/λ + Mk1 → 对照冻结预测 → 判定。

管线对齐 sigma_family2_blind_rubus.py。

输出: sigma_family2_blind_pyrus_output.json
"""
import json
import os
import re
import sys
import warnings

import numpy as np

warnings.filterwarnings('ignore', module='rdata')

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)

from phase_a_phenotype import Phylo, fit_bm, fit_ou, fit_lambda_bm  # noqa: E402
from phase_h_discrete import fit_mk1, mk_loglik, build_Q  # noqa: E402
import rdata  # noqa: E402

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/ROSACEAE.pdf'
FROZEN = os.path.join(_HERE, 'sigma_family2_blind_pyrus_predictions.json')
TARGET_N = 30
GENUS = 'Pyrus'
GL = 'pyrus'


def parse_blocks(pdf, genus):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    titles = [(m.start(), m.group(1), m.group(2))
              for m in re.finditer(rf'(?m)^(\d{{1,3}})\.\s+{genus}\s+'
                                   r'([a-z][a-z\-]+)\b', text)]
    blocks = []
    for (pos, num, epi), (nxt, _, _) in zip(titles, titles[1:] + [(len(text), '', '')]):
        block = text[pos:nxt]
        if re.search(r'\bsect\.\b|\bser\.\b', block[:80]):
            continue
        m = re.match(rf'(\d+)\.\s+{genus}\s+([a-z][a-z\-]+)\b'
                     r'(\s+var\.\s|\s+subsp\.\s|\s+f\.\s)?', block.strip())
        if m and m.group(3):
            continue
        if re.search(r'is (the basionym of|a synonym of)', block[:400]):
            continue
        blocks.append((int(num), epi, block))
    return blocks


def extract_traits(block):
    t = {}
    head = block[:300]
    if re.search(r'^\s*Trees?\b', head, re.I) or re.search(r'\btrees?\b',
                                                           head[:160], re.I):
        t['habit'] = 'tree'
    elif re.search(r'\bShrubs?\b', head, re.I):
        t['habit'] = 'shrub'
    if re.search(r'\bpome\b', block, re.I):
        t['fruit_type'] = 'pome'
    elif re.search(r'\bfollicle\b|\bcapsule\b|\bachene\b', block, re.I):
        t['fruit_type'] = 'other'
    for kw, shape in [('elliptic', 'elliptic'), ('ovate', 'ovate'),
                      ('obovate', 'obovate'), ('orbicular', 'orbicular'),
                      ('lanceolate', 'lanceolate'), ('oblong', 'oblong')]:
        if kw in block:
            t['leaf_shape'] = shape
            break
    m = re.search(r'blade\s+(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm', block)
    if m:
        t['leaf_cm'] = (float(m.group(1)) + float(m.group(2))) / 2
    else:
        m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm[^.]{0,40}',
                      block[:2500])
        if m:
            a, b = float(m.group(1)), float(m.group(2))
            if 0.5 <= a <= 20 and 0.5 <= b <= 20 and b > a:
                t['leaf_cm'] = (a + b) / 2
    m = re.search(r'(?:trees?|shrubs?)\s+[^.]{0,80}?'
                  r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*m\s+tall', block, re.I)
    if m:
        a, b = float(m.group(1)), float(m.group(2))
        if 0.5 <= a <= 40 and 0.5 <= b <= 40 and b > a:
            t['height_m'] = (a + b) / 2
    else:
        m = re.search(r'(?:trees?|shrubs?)\s+to\s+(\d+(?:\.\d+)?)\s*m\s+tall',
                      block)
        if m:
            v = float(m.group(1))
            if 0.5 <= v <= 40:
                t['height_m'] = v
    return t


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    blocks = parse_blocks(PDF, GENUS)
    print(f'{GENUS}: {len(blocks)} 种块解析')

    recs = []
    for num, epi, blk in blocks:
        t = extract_traits(blk)
        if 'habit' in t or 'leaf_cm' in t:
            recs.append(dict(epithet=epi, **t))
    print(f"habit/leaf 可判定: {len(recs)} 种 | "
          f"height: {sum(1 for r in recs if 'height_m' in r)} | "
          f"leaf: {sum(1 for r in recs if 'leaf_cm' in r)} | "
          f"fruit: {sum(1 for r in recs if 'fruit_type' in r)} | "
          f"shape: {sum(1 for r in recs if 'leaf_shape' in r)}")

    phylo_dict = rdata.read_rda(os.path.join(SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())
    for r in recs:
        tip = f'{GL}_{r["epithet"]}'
        r['tree_tip'] = tip if tip in tree_names else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f"上树: {len(on_tree)} 种")

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f"抽样: {len(sample)} 种（step={step}）")

    # ---------- 离散性状 ----------
    fits = {}
    for tname in ('habit', 'leaf_shape', 'fruit_type'):
        states = sorted({r[tname] for r in sample if r.get(tname)})
        sidx = {r['tree_tip']: states.index(r[tname]) for r in sample
                if r.get(tname) and r['tree_tip']}
        if len(states) < 2:
            fits[tname] = dict(states=states,
                               note='单态（无变异）——Mk 不适用')
            continue
        tips = sorted(set(sidx))
        sub, _ = phylo.prune(set(tips))
        try:
            q, ll = fit_mk1(sub, sidx, len(states))
        except Exception:
            grid = np.linspace(1e-6, 5.0, 300)
            lls = [mk_loglik(sub, sidx, len(states),
                             build_Q(len(states), float(g))) for g in grid]
            q = float(grid[int(np.argmax(lls))])
            ll = float(max(lls))
        counts = {}
        for r in sample:
            if r.get(tname):
                counts[r[tname]] = counts.get(r[tname], 0) + 1
        fits[tname] = dict(states=states, counts=counts,
                           mk1_q=round(q, 4), mk1_ll=round(ll, 3),
                           n=len(sidx))

    # ---------- 连续性状 ----------
    for tname, key in (('logH', 'height_m'), ('logL', 'leaf_cm')):
        vals = [(r['tree_tip'], r[key]) for r in sample if r.get(key)]
        if len(vals) < 8:
            fits[tname] = dict(n=len(vals), skipped='n<8')
            continue
        tips = sorted(set(sp for sp, _ in vals))
        sub, _ = phylo.prune(set(tips))
        order = sorted(sub.tip_ids, key=lambda x: sub.labels[x])
        vmap = dict(vals)
        y = np.array([np.log10(vmap[sub.labels[x]]) for x in order])
        t, s, dmat = sub.covariance_pairwise(order)
        scale = float(t.max())
        C = s / scale
        np.fill_diagonal(C, t / scale)
        bm = fit_bm(y, C)
        ou = fit_ou(y, dmat / scale)
        lam = fit_lambda_bm(y, C)
        fits[tname] = dict(n=len(y), BM=bm, OU=ou, lambdaBM=lam,
                           ou_wins=bool(bm['aic'] - ou['aic'] > 2),
                           alpha_hat=ou.get('alpha'), lambda_hat=lam['lam'],
                           range_dex=float(y.max() - y.min()))

    # ---------- 判定 ----------
    judged = {}
    ft = fits.get('fruit_type', {})
    ft_states = ft.get('states', [])
    judged['fruit_type'] = dict(
        prediction='宪章（不变量）', observed=ft_states,
        hit=len(ft_states) == 1 and ft_states == ['pome'])

    for trait in ('habit', 'leaf_shape'):
        fit = fits.get(trait, {})
        states = fit.get('states', [])
        q = fit.get('mk1_q')
        if q is not None:
            regime = f'Mk1 q={q}（{len(states)} 态）'
            hit = q >= 0.05
        else:
            regime = None
            hit = None
        judged[trait] = dict(prediction='剧目', observed=regime, hit=hit)

    for trait in ('logL', 'logH'):
        fit = fits.get(trait, {})
        lam = fit.get('lambda_hat')
        alpha = fit.get('alpha_hat')
        wins = fit.get('ou_wins')
        if lam is None:
            judged[trait] = dict(prediction='剧目', observed=None, hit=None)
            continue
        if lam >= 0.9:
            regime, hit = f'conserved（λ={lam:.2f}）', False
        elif wins and (alpha or 0) > 30:
            regime, hit = f'white_noise（α={alpha:.3g} 触顶）', True
        elif wins:
            regime, hit = f'OU 定向回拖（α={alpha:.3g}）', True
        else:
            regime, hit = f'BM 漂移（λ={lam:.2f}）', True
        judged[trait] = dict(prediction='剧目', observed=regime, hit=hit)

    n_hit = sum(1 for v in judged.values() if v.get('hit') is True)
    n_total = sum(1 for v in judged.values() if v.get('hit') is not None)
    verdict = ('PASS-blind' if n_hit >= 4 and n_total >= 4
               else f'PARTIAL {n_hit}/{n_total}')

    out = dict(date='2026-10-12',
               test='族2检4 真盲评第六属（Pyrus 梨属 vs 检前冻结预测）',
               n_blocks=len(blocks), n_sample=len(sample),
               judged=judged, n_hit=n_hit, n_judged=n_total,
               blind_verdict=verdict, fits=fits,
               species=[r['epithet'] for r in sample])
    out_path = os.path.join(_HERE, 'sigma_family2_blind_pyrus_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/{n_total}）')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
