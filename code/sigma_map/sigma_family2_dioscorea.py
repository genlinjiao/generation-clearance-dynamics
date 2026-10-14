#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_dioscorea.py — 族2检13 真盲评第十四属 Dioscorea 薯蓣属。

藤本属样本外：三候选预检均全藤本单态——本检=双判据负适用域
样本外（单态藤本属→生活型宪章化，双判据不触发域确认）。
fruit capsule 宪章 53/53 显式（史上最强可判性）。缠绕方向
描述层记录不判定。冻结先行。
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/DIOSCOREACEAE.published.pdf'
FREEZE = os.path.join(_HERE, 'sigma_family2_dioscorea_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_dioscorea_output.json')
GENUS = 'Dioscorea'
TARGET_N = 30

FRUIT_KW = re.compile(r'\b(capsul\w*|berr\w*)', re.I)
HABIT_KW = re.compile(r'\b(vines?|twining|climbing)', re.I)
SHAPE_WORDS = ['sagittate', 'cordate', 'triangular', 'ovate',
               'lanceolate', 'linear', 'oblong', 'elliptic', 'orbicular']
TWINE_KW = re.compile(r'twining (?:to the )?(left|right)|'
                      r'(sinistrorse|dextrorse)', re.I)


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
        if epi in ('sect', 'ser', 'subg'):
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
    m = FRUIT_KW.search(block)
    if m:
        w = m.group(1).lower()
        t['fruit'] = 'berry' if w.startswith('berr') else 'capsule'
    head = block[:800]
    if HABIT_KW.search(head):
        t['habit'] = 'vine'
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
    tw = TWINE_KW.search(block)
    if tw:
        t['twining'] = (tw.group(1) or tw.group(2) or '').lower()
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
    n_vine = sum(1 for r in recs if r.get('habit') == 'vine')
    n_cap = sum(1 for r in recs if r.get('fruit') == 'capsule')
    n_ber = sum(1 for r in recs if r.get('fruit') == 'berry')
    tw = {}
    for r in recs:
        if r.get('twining'):
            tw[r['twining']] = tw.get(r['twining'], 0) + 1
    print(f"fruit: capsule {n_cap} + berry {n_ber}（反例候选如实）")
    print(f"habit vine: {n_vine} | leaf: "
          f"{sum(1 for r in recs if 'leaf_cm' in r)} | "
          f"shape: {sum(1 for r in recs if 'leaf_shape' in r)}")
    print(f"缠绕方向（描述层）: {tw}")

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in recs:
        tip = 'dioscorea_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f'上树: {len(on_tree)} 种')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f'抽样: {len(sample)} 种（step={step}）')

    fits = {}
    for tname, key in (('logL', 'leaf_cm'),):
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
        generic_hit=len(fts) == 1 and fts[0] == 'capsule',
        calibrated_hit=len(fts) == 1 and fts[0] == 'capsule')

    hb = mk_fits.get('habit', {})
    states = hb.get('states', [])
    mono_vine = states == ['vine']
    judged['habit'] = dict(
        regime=(f"单态 vine（生活型宪章化——双判据不触发域确认）"
                if mono_vine else f"态 {states}"),
        generic_pred=pre['habit']['generic'],
        calibrated_pred=pre['habit']['calibrated'],
        generic_hit=mono_vine, calibrated_hit=mono_vine)

    ls = mk_fits.get('leaf_shape', {})
    q = ls.get('mk1_q')
    states = ls.get('states', [])
    if q is not None:
        regime = f'剧目 q={q}（{len(states)} 态 {states}）'
        gh = len(states) >= 3
        ch = 3 <= len(states) <= 5
    else:
        regime = f'单态 {states}'
        gh = ch = False
    judged['leaf_shape'] = dict(regime=regime,
                                generic_pred=pre['leaf_shape']['generic'],
                                calibrated_pred=pre['leaf_shape']
                                ['calibrated'],
                                generic_hit=gh, calibrated_hit=ch)

    fit = fits.get('logL', {})
    lam = fit.get('lambda_hat')
    if lam is None:
        judged['logL'] = dict(regime=None, generic_hit=None,
                              calibrated_hit=None)
    else:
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
        judged['logL'] = dict(regime=regime,
                              generic_pred=pre['logL']['generic'],
                              calibrated_pred=pre['logL']['calibrated'],
                              generic_hit=gh, calibrated_hit=ch)

    judged['logH'] = dict(
        regime='n=0 悬置（藤本属无高度描述——冻结预登记）',
        generic_pred=pre['logH']['generic'],
        calibrated_pred=pre['logH']['calibrated'],
        generic_hit=None, calibrated_hit=None)

    g = sum(1 for v in judged.values() if v.get('generic_hit'))
    c = sum(1 for v in judged.values() if v.get('calibrated_hit'))
    n_ev = sum(1 for v in judged.values()
               if v.get('generic_hit') is not None)

    verdict = (f'真盲评通过（generic {g}/{n_ev}）'
               if g >= 2 else f'真盲评失配（generic {g}/{n_ev}）')

    out = dict(date='2026-10-14',
               test='族2检13 真盲评第十四属 Dioscorea（藤本属样本外）',
               n_blocks=len(blocks), n_capsule=n_cap, n_berry=n_ber,
               n_vine=n_vine, twining_desc=tw,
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
