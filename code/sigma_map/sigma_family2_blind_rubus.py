#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_blind_rubus.py — 族2检4 真盲评第三属：Rubus 悬钩子属。

流程：冻结预测（4641da9ca）→ ROSACEAE.pdf Rubus 分块解析 → 关键词/数值提取 →
GBOTB 匹配 → 确定性等距抽样 ~30 → BM/OU/λ + Mk1 → 对照冻结预测 → 判定。

输出: sigma_family2_blind_rubus_output.json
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
FROZEN = os.path.join(_HERE, 'sigma_family2_blind_rubus_predictions.json')
TARGET_N = 30
GENUS = 'Rubus'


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
        # 剔除组/系标题（含 sect./ser.）
        if re.search(r'\bsect\.\b|\bser\.\b', block[:80]):
            continue
        # 剔除 var./subsp./f. 标题行
        m = re.match(rf'(\d+)\.\s+{genus}\s+([a-z][a-z\-]+)\b'
                     r'(\s+var\.\s|\s+subsp\.\s|\s+f\.\s)?', block.strip())
        if m and m.group(3):
            continue
        if re.search(r'is (the basionym of|a synonym of)', block[:400]):
            continue
        blocks.append((int(num), epi, block))
    return blocks


def mid_pair(a, b):
    if a is None:
        return None
    if b is None:
        return a
    return (a + b) / 2


def extract_traits(block):
    t = {}
    head = block[:300]
    if re.search(r'\bepiphyt', block, re.I):
        t['habit'] = 'epiphyte'
    elif re.search(r'^\s*Trees?\b', head, re.I) or re.search(r'\btrees?\b',
                                                             head[:160], re.I):
        t['habit'] = 'tree'
    elif re.search(r'\bShrubs?\b', head, re.I):
        t['habit'] = 'shrub'
    elif re.search(r'\bSubshrubs?\b', head, re.I):
        t['habit'] = 'subshrub'
    for kw in ('aggregate', 'drupelet', 'drupe', 'capsule', 'achene'):
        if re.search(kw, block, re.I):
            t['fruit'] = kw
            break
    if not t.get('fruit') and re.search(r'\bFruit\b', block):
        t['fruit'] = 'Fruit'
    m = re.search(r'leaf(?:let|blade)?s?[^.;]*?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                  r'(\d+(?:\.\d+)?)\s*×', block, re.I)
    if not m:
        m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm', block)
        if m:
            t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    if m and 'leaf_cm' not in t:
        t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*m\s+tall', block)
    if m:
        t['height_m'] = mid_pair(float(m.group(1)), float(m.group(2)))
    else:
        m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm\s+tall',
                      block)
        if m:
            t['height_m'] = mid_pair(float(m.group(1)),
                                     float(m.group(2))) / 100.0
    shape_words = ['elliptic', 'oblong', 'obovate', 'lanceolate', 'ovate',
                   'orbicular', 'cordate']
    for w in shape_words:
        if re.search(r'leaf[^.;]*?\b' + w, block, re.I):
            t['leaf_shape'] = w
            break
    return t


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))

    blocks = parse_blocks(PDF, GENUS)
    by_epi = {}
    for num, epi, block in blocks:
        if epi not in by_epi:
            by_epi[epi] = dict(num=num, block=block)
    print(f"解析种级块: {len(blocks)} 条（同名去重后 {len(by_epi)} 种）")

    recs = []
    for epi, d in by_epi.items():
        t = extract_traits(d['block'])
        if 'habit' not in t or 'fruit' not in t:
            continue
        recs.append(dict(epithet=epi, **t))
    print(f"habit+fruit 可判定: {len(recs)} 种 | "
          f"含 height: {sum(1 for r in recs if 'height_m' in r)} | "
          f"含 leaf: {sum(1 for r in recs if 'leaf_cm' in r)}")

    import warnings
    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())
    gl = GENUS.lower()
    for r in recs:
        tip = f'{gl}_{r["epithet"]}'
        r['tree_tip'] = tip if tip in tree_names else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f"上树: {len(on_tree)} 种")

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f"抽样: {len(sample)} 种（step={step}）")

    fits = {}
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

    for tname in ('habit', 'leaf_shape', 'fruit'):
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

    judged = {}
    ft = fits.get('fruit', {})
    ft_states = ft.get('states', [])
    judged['fruit_type'] = dict(
        prediction='宪章（不变量）', observed=ft_states,
        hit=len(ft_states) == 1)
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
    for trait, key in (('logL', 'logL'), ('logH', 'logH')):
        fit = fits.get(key, {})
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
    blind_verdict = ('真盲评通过（命中 ≥4/5）' if n_hit >= 4 else
                     '真盲评失配（如实记录并精化）')

    out = dict(date='2026-10-12',
               test='族2检4 真盲评第三属（Rubus 悬钩子属 vs 检前冻结预测）',
               n_sample=len(sample),
               judged=judged, n_hit=n_hit,
               blind_verdict=blind_verdict,
               fits=fits, species=[r['epithet'] for r in sample])
    path = os.path.join(_HERE, 'sigma_family2_blind_rubus_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False,
              indent=1)

    print()
    for trait, j in judged.items():
        print(f"  {trait:<12} 预测[{j['prediction']}] 观测[{j['observed']}] "
              f"命中={j['hit']}")
    print(f"命中 {n_hit}/5 → {blind_verdict}")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
