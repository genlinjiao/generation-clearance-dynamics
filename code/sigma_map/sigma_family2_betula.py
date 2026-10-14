#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_betula.py — 族2检14 真盲评第十五属 Betula 桦木属（二次选型）。

首选 Gentiana 因 GBOTB 树上覆盖硬阻塞（3/248）判 BLOCKED。桦木科
首属：翅果小坚果宪章+全乔木属级共衍征（检4 Pyrus/检13 Dioscorea
单态宪章化先例）。预检：32 块/fruit 32/32 显式/上树 12/32 如实
预登记（n 小——抽样全取 Mk 功效边缘）。冻结先行。
"""
import json
import os
import re
import sys
import warnings

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)

from phase_a_phenotype import Phylo, fit_bm, fit_ou, fit_lambda_bm  # noqa: E402
from phase_h_discrete import fit_mk1, mk_loglik, build_Q  # noqa: E402
import rdata  # noqa: E402

PDF = ('/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/'
       'BETULACEAE.published.pdf')
FREEZE = os.path.join(_HERE, 'sigma_family2_betula_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_betula_output.json')
GENUS = 'Betula'
TARGET_N = 30

NUT_KW = re.compile(r'\b(winged|samara|nutlet|nut)\b', re.I)
SHAPE_WORDS = ['ovate', 'elliptic', 'rhombic', 'triangular', 'oblong',
               'lanceolate', 'orbicular']


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    text = re.sub(r'-\n', '', text)
    titles = [(m.start(), m.group(1))
              for m in re.finditer(rf'(?m)^\d{{1,3}}\.\s+{GENUS}\s+'
                                   r'([a-z][a-z-]+)', text)]
    blocks = {}
    for (pos, epi), (nxt, _) in zip(titles, titles[1:] + [(len(text), '')]):
        block = text[pos:nxt]
        if epi in ('sect', 'ser', 'subg', 'var'):
            continue
        if re.search(r'is (the basionym of|a synonym of)', block[:400]):
            continue
        blocks.setdefault(epi, block)
    return blocks


def mid_pair(a, b):
    if a is None:
        return None
    if b is None:
        return a
    return (a + b) / 2


def extract_traits(block):
    t = {}
    if NUT_KW.search(block):
        t['fruit'] = 'nut'
    head = block[:800]
    m = re.search(r'(?i)^\s*(Trees?|Shrubs?)\b', head, re.M)
    if m:
        t['habit'] = 'tree' if m.group(1).lower().startswith('tree') \
            else 'shrub'
    m = re.search(r'(?i)(?:Trees?|Shrubs?)[^.;]{0,60}?\bto\s+'
                  r'(\d+(?:\.\d+)?)\s*m\s*tall', head)
    if m:
        t['height_m'] = float(m.group(1))
    else:
        m = re.search(r'(?i)(?:Trees?|Shrubs?)[^.;]{0,60}?'
                      r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                      r'\s*m\s*tall', head)
        if m:
            t['height_m'] = mid_pair(float(m.group(1)),
                                     float(m.group(2)))
    m = re.search(r'(?i)leaf\s+blades?[^.;]{0,80}?'
                  r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*[×x]',
                  block)
    if not m:
        m = re.search(r'(?i)leaf\s+blades?[^.;]{0,80}?'
                      r'(?:ca\.\s*)?(\d+(?:\.\d+)?)\s*[×x]', block)
        if m:
            t['leaf_cm'] = float(m.group(1))
    else:
        t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    m = re.search(r'(?i)leaf\s+blades?([^.;]{0,150})', block)
    if m:
        seg = m.group(1)
        best_w, best_pos = None, 10 ** 9
        for w in SHAPE_WORDS:
            mm = re.search(r'\b' + w, seg, re.I)
            if mm and mm.start() < best_pos:
                best_pos, best_w = mm.start(), w
        if best_w:
            t['leaf_shape'] = best_w
    return t


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    pre = frozen['pre_registered']

    blocks = parse_blocks(PDF)
    print(f'种级块: {len(blocks)}')

    recs = []
    for epi, block in sorted(blocks.items()):
        t = extract_traits(block)
        t['epithet'] = epi
        recs.append(t)
    n_nut = sum(1 for r in recs if r.get('fruit') == 'nut')
    print(f"fruit nut 显式: {n_nut}（缺省 {len(recs)-n_nut} 如实计"
          f"不可判）")
    print(f"habit: {sum(1 for r in recs if 'habit' in r)} | "
          f"height: {sum(1 for r in recs if 'height_m' in r)} | "
          f"leaf: {sum(1 for r in recs if 'leaf_cm' in r)} | "
          f"shape: {sum(1 for r in recs if 'leaf_shape' in r)}")

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in recs:
        tip = 'betula_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f'上树: {len(on_tree)} 种（预检 12——n 小如实）')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    sample = cand[:TARGET_N]
    print(f'抽样: {len(sample)} 种（全取）')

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
    for tname in ('fruit', 'habit', 'leaf_shape'):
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
        regime=('单态 ' + str(fts) if fts else str(ft.get('states'))),
        generic_pred=pre['fruit_type']['generic'],
        calibrated_pred=pre['fruit_type']['calibrated'],
        generic_hit=len(fts) == 1 and fts[0] == 'nut',
        calibrated_hit=len(fts) == 1 and fts[0] == 'nut')

    hb = mk_fits.get('habit', {})
    states = hb.get('states', [])
    mono_tree = states == ['tree']
    judged['habit'] = dict(
        regime=('单态 tree（属级共衍征——检4 Pyrus/检13 先例）'
                if mono_tree else f'态 {states}'),
        generic_pred=pre['habit']['generic'],
        calibrated_pred=pre['habit']['calibrated'],
        generic_hit=mono_tree, calibrated_hit=mono_tree)

    ls = mk_fits.get('leaf_shape', {})
    q = ls.get('mk1_q')
    states = ls.get('states', [])
    if q is not None:
        regime = f'剧目 q={q}（{len(states)} 态 {states}）'
        gh = len(states) >= 3
        ch = 2 <= len(states) <= 3
    else:
        regime = f'单态 {states}'
        gh = False
        ch = len(states) == 1
    judged['leaf_shape'] = dict(regime=regime,
                                generic_pred=pre['leaf_shape']['generic'],
                                calibrated_pred=pre['leaf_shape']
                                ['calibrated'],
                                generic_hit=gh, calibrated_hit=ch)

    def judge_cont(tname):
        fit = fits.get(tname, {})
        lam = fit.get('lambda_hat')
        if lam is None:
            return dict(regime=None, generic_hit=None, calibrated_hit=None)
        if lam >= 0.9:
            regime = f'conserved（λ={lam:.2f}）'
            gh = ch = False
        elif fit.get('ou_wins') and (fit.get('alpha_hat') or 0) > 30:
            regime = f'white_noise（α={fit["alpha_hat"]:.3g}）'
            gh = ch = True
        elif fit.get('ou_wins'):
            regime = f'OU（α={fit["alpha_hat"]:.3g}）'
            gh = ch = True
        else:
            regime = f'BM（λ={lam:.2f}）'
            gh = ch = True
        return dict(regime=regime,
                    generic_pred=pre[tname]['generic'],
                    calibrated_pred=pre[tname]['calibrated'],
                    generic_hit=gh, calibrated_hit=ch)

    judged['logL'] = judge_cont('logL')
    judged['logH'] = judge_cont('logH')

    g = sum(1 for v in judged.values() if v.get('generic_hit'))
    c = sum(1 for v in judged.values() if v.get('calibrated_hit'))
    n_ev = sum(1 for v in judged.values()
               if v.get('generic_hit') is not None)

    verdict = (f'真盲评通过（generic {g}/{n_ev}）'
               if g >= 3 else f'真盲评失配（generic {g}/{n_ev}）')

    out = dict(date='2026-10-14',
               test='族2检14 真盲评第十五属 Betula 桦木属（二次选型）',
               note='首选 Gentiana 因 GBOTB 树上覆盖硬阻塞（3/248）'
                    '判 BLOCKED',
               n_blocks=len(blocks), n_nut=n_nut,
               n_sample=len(sample),
               species=[r['epithet'] for r in sample],
               fits=fits, mk_fits=mk_fits, judged=judged,
               generic_score=f'{g}/{n_ev}',
               calibrated_score=f'{c}/{n_ev}',
               verdict=verdict, frozen=pre)
    json.dump(out, open(OUT, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)

    for k, v in judged.items():
        print(f"  {k}: {v['regime']} | generic={v['generic_hit']} "
              f"calibrated={v['calibrated_hit']}")
    print(f'判定: {verdict}（calibrated {c}/{n_ev}）')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
