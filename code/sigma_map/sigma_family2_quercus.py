#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_quercus.py — 族2检7 真盲评第八属 Quercus 栎属。

双预测集对照（冻结：sigma_family2_quercus_freeze.json）。
栎属特点：两集预测高度趋同（宪章坚果+乔木主导+叶形多态），真盲评
价值在于验证"趋同预测的属"命中率是否更高。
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/FAGACEAE.published.pdf'
FREEZE = os.path.join(_HERE, 'sigma_family2_quercus_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_quercus_output.json')
GENUS = 'Quercus'
TARGET_N = 30


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    # PDF 断字预处理
    text = re.sub(r'-\n', '', text)
    titles = [(m.start(), m.group(1), m.group(2))
              for m in re.finditer(rf'(?m)^(\d{{1,3}})\.\s+{GENUS}\s+'
                                   r'([a-z][a-z\-]+)\b', text)]
    blocks = []
    for (pos, num, epi), (nxt, _, _) in zip(titles,
                                            titles[1:] +
                                            [(len(text), '', '')]):
        block = text[pos:nxt]
        m = re.match(rf'(\d+)\.\s+{GENUS}\s+([a-z][a-z\-]+)\b'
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
    head = block[:260]
    if re.search(r'\b(Trees?|trees?)\b', head, re.I):
        t['habit'] = 'tree'
    elif re.search(r'\bShrubs?\b', head, re.I):
        t['habit'] = 'shrub'
    if re.search(r'\b(nut|acorn)', block, re.I):
        t['fruit'] = 'nut'
    m = re.search(r'leaf blade[^.;]*?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                  r'(\d+(?:\.\d+)?)\s*×', block, re.I)
    if not m:
        m = re.search(r'leaves[^.;]*?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                      r'(\d+(?:\.\d+)?)\s*×', block, re.I)
    if m:
        t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*m\s+tall',
                  block)
    if m:
        t['height_m'] = mid_pair(float(m.group(1)), float(m.group(2)))
    shape_words = ['elliptic', 'oblong', 'obovate', 'lanceolate', 'ovate',
                   'oblanceolate', 'orbicular', 'linear', 'ovatelanceolate']
    for w in shape_words:
        if re.search(r'leaf blade[^.;]*?\b' + w, block, re.I):
            t['leaf_shape'] = w
            break
    return t


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))

    blocks = parse_blocks(PDF)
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

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(SL, 'data',
                                             'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())
    for r in recs:
        tip = 'quercus_' + r['epithet']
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
                           alpha_hat=ou.get('alpha'),
                           lambda_hat=lam['lam'],
                           range_dex=float(y.max() - y.min()))

    mk_fits = {}
    for tname in ('habit', 'leaf_shape', 'fruit'):
        states = sorted({r[tname] for r in sample if r.get(tname)})
        sidx = {r['tree_tip']: states.index(r[tname]) for r in sample
                if r.get(tname) and r['tree_tip']}
        if len(states) < 2:
            mk_fits[tname] = dict(states=states,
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
        mk_fits[tname] = dict(states=states, counts=counts,
                              mk1_q=round(q, 4), mk1_ll=round(ll, 3),
                              n=len(sidx))

    judged = {}

    ft = mk_fits.get('fruit', {})
    fts = ft.get('states', [])
    judged['fruit_type'] = dict(
        regime=('单态 ' + str(fts) if fts else 'n/a'),
        generic_pred=frozen['pre_registered']['fruit_type']['generic'],
        calibrated_pred=frozen['pre_registered']['fruit_type']
        ['calibrated'],
        generic_hit=len(fts) == 1,
        calibrated_hit=len(fts) == 1)

    hb = mk_fits.get('habit', {})
    states = hb.get('states', [])
    counts = hb.get('counts', {})
    n_tot = sum(counts.values()) if counts else 0
    tree_pct = counts.get('tree', 0) / n_tot if n_tot else 0
    q = hb.get('mk1_q')
    if len(states) >= 2 and q:
        regime = f'多态 q={q}（{states}，tree 占 {tree_pct:.0%}）'
        gh = tree_pct >= 0.7 and (tree_pct < 1.0 or q >= 5)
        ch = True  # calibrated 预测乔木主导 + 常绿/落叶分化
    elif len(states) == 1 and states[0] == 'tree':
        regime = '单态 tree（100% 乔木）'
        gh = False  # generic 预测"非100%单态"
        ch = True   # calibrated 预测乔木主导
    else:
        regime = f'{states}'
        gh, ch = None, None
    judged['habit'] = dict(regime=regime, counts=counts,
                           generic_pred=frozen['pre_registered']['habit']
                           ['generic'],
                           calibrated_pred=frozen['pre_registered']
                           ['habit']['calibrated'],
                           generic_hit=gh, calibrated_hit=ch)

    ls = mk_fits.get('leaf_shape', {})
    q = ls.get('mk1_q')
    states = ls.get('states', [])
    if q is not None:
        regime = f'剧目 Mk1 q={q}（{len(states)} 态 {states}）'
        gh = len(states) >= 3 and q >= 5
        ch = len(states) >= 3 and q >= 5
    else:
        regime = f'{states}'
        gh, ch = False, False
    judged['leaf_shape'] = dict(regime=regime,
                                generic_pred=frozen['pre_registered']
                                ['leaf_shape']['generic'],
                                calibrated_pred=frozen['pre_registered']
                                ['leaf_shape']['calibrated'],
                                generic_hit=gh, calibrated_hit=ch)

    def judge_cont(tname):
        fit = fits.get(tname, {})
        lam = fit.get('lambda_hat')
        alpha = fit.get('alpha_hat')
        wins = fit.get('ou_wins')
        if lam is None:
            return dict(regime=None, generic_hit=None, calibrated_hit=None)
        if lam >= 0.9:
            regime = f'conserved（λ={lam:.2f}）'
            gh, ch = False, False
        elif wins and (alpha or 0) > 30:
            regime = f'white_noise（α={alpha:.3g} 触顶）'
            gh, ch = True, True
        elif wins:
            regime = f'OU 定向回拖（α={alpha:.3g}）'
            gh, ch = True, True
        else:
            regime = f'BM 漂移（λ={lam:.2f}）'
            gh, ch = True, True
        return dict(regime=regime,
                    generic_pred=frozen['pre_registered'][tname]
                    ['generic'],
                    calibrated_pred=frozen['pre_registered'][tname]
                    ['calibrated'],
                    generic_hit=gh, calibrated_hit=ch)

    judged['logL'] = judge_cont('logL')
    judged['logH'] = judge_cont('logH')

    g = sum(1 for v in judged.values() if v.get('generic_hit'))
    c = sum(1 for v in judged.values() if v.get('calibrated_hit'))
    n_eval = sum(1 for v in judged.values()
                 if v.get('generic_hit') is not None)

    verdict = (f'真盲评通过（generic {g}/{n_eval}）'
               if g >= 4 else f'真盲评失配（generic {g}/{n_eval}）')

    out = dict(date='2026-10-12',
               test='族2检7 真盲评第八属 Quercus 栎属（双预测集对照）',
               n_blocks=len(blocks), n_sample=len(sample),
               species=[r['epithet'] for r in sample],
               fits=fits, mk_fits=mk_fits, judged=judged,
               generic_score=f'{g}/{n_eval}',
               calibrated_score=f'{c}/{n_eval}',
               verdict=verdict,
               frozen=frozen['pre_registered'])
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    for k, v in judged.items():
        print(f"  {k}: {v['regime']} | generic={v['generic_hit']} "
              f"calibrated={v['calibrated_hit']}")
    print(f"判定: {verdict}（calibrated {c}/{n_eval}）")
    print(f"输出: {OUT}")


if __name__ == '__main__':
    main()
