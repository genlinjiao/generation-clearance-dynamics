#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_euphorbia.py — 族2检37 真盲评第卅七属 Euphorbia
大戟属（EUPHORBIACEAE 首属，capsule 宪章+生活型六态谱）。
冻结先行（d50fd0217）。只用显式种判定（检19/检21 策略）。"""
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
       'Euphorbiaceae.pdf')
FREEZE = os.path.join(_HERE, 'sigma_family2_euphorbia_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_euphorbia_output.json')
GENUS = 'Euphorbia'
TARGET_N = 30

CAPSULE_KW = re.compile(r'\bcapsules?\b', re.I)
SHAPE_WORDS = ['linear', 'lanceolate', 'ovate', 'elliptic', 'oblong',
               'obovate', 'spatulate', 'cordate', 'orbicular',
               'ovate-lanceolate', 'obovate-oblong', 'reniform',
               'filiform', 'obovate-orbicular', 'oblong-linear']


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
        if epi in ('sect', 'ser', 'subg', 'f', 'var'):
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
    if CAPSULE_KW.search(block):
        t['fruit'] = 'capsule'
    head = block[:600]
    # habit：大类词+生活史词双段（FOC 大戟科惯例）
    m = re.search(r'(?i)^\s*(herbs?|subshrubs?|shrubs?|trees?)\b',
                  head, re.M)
    habit = None
    if m:
        cat = m.group(1).lower()
        m2 = re.search(r'(?i)\b(annuals?|biennials?|perennials?)\b',
                       head[:m.end() + 60])
        if m2:
            w = m2.group(1).lower()
            habit = ('annual' if w.startswith('annual')
                     else 'biennial' if w.startswith('biennial')
                     else 'perennial')
        else:
            habit = ('subshrub' if cat.startswith('subshrub')
                     else 'shrub' if cat.startswith('shrub')
                     else 'tree' if cat.startswith('tree') else None)
    if habit:
        t['habit'] = habit
    # height：cm tall 或 m tall（×100）
    m = re.search(r'(?i)(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                  r'\s*cm\s+tall', head)
    if m:
        t['height_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    else:
        m = re.search(r'(?i)(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                      r'\s*m\s+tall', head)
        if m:
            t['height_cm'] = mid_pair(float(m.group(1)) * 100,
                                      float(m.group(2)) * 100)
        else:
            m = re.search(r'(?i)(\d+(?:\.\d+)?)\s*cm\s+tall', head)
            if m:
                t['height_cm'] = float(m.group(1))
    for pat in (r'(?i)leaf\s+blades?[^.;]{0,80}?'
                r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm',
                r'(?i)leaves[^.;]{0,80}?'
                r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm'):
        m = re.search(pat, block)
        if m:
            t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
            break
    for pat in (r'(?i)leaf\s+blades?([^.;]{0,150})',
                r'(?i)leaves([^.;]{0,150})'):
        m = re.search(pat, block)
        if m:
            seg = m.group(1)
            best_w, best_pos = None, 10 ** 9
            for w in SHAPE_WORDS:
                mm = re.search(r'\b' + w, seg, re.I)
                if mm and mm.start() < best_pos:
                    best_pos, best_w = mm.start(), w
            if best_w:
                t['leaf_shape'] = best_w
                break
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
    explicit = [r for r in recs if r.get('fruit')]
    print(f'capsule 显式: {len(explicit)}/{len(recs)}')
    hc = {}
    for r in explicit:
        h = r.get('habit', 'NONE')
        hc[h] = hc.get(h, 0) + 1
    print(f'habit 显式池: {hc}')
    print(f'height: {sum(1 for r in explicit if "height_cm" in r)} | '
          f'leaf: {sum(1 for r in explicit if "leaf_cm" in r)} | '
          f'shape: {sum(1 for r in explicit if "leaf_shape" in r)}')

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in explicit:
        tip = 'euphorbia_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in explicit if r['tree_tip']]
    print(f'上树（显式池内）: {len(on_tree)} 种')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f'抽样: {len(sample)} 种（step={step}）')

    fits = {}
    for tname, key in (('logH', 'height_cm'), ('logL', 'leaf_cm')):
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
    counts = hb.get('counts', {})
    q = hb.get('mk1_q')
    wood = {'subshrub', 'shrub', 'tree'}
    herb_states = sorted(s for s in states if s not in wood)
    n_herb_s = len(herb_states)
    regime_h = (f'态 {states} 计 {counts} q={q}（草本轴 {herb_states}）')
    gh_habit = len(states) >= 3 and (q or 0) >= 5
    ch_habit = (n_herb_s == 2 and all(s in ('annual', 'perennial')
                                      for s in herb_states))
    judged['habit'] = dict(
        regime=regime_h,
        generic_pred=pre['habit']['generic'],
        calibrated_pred=pre['habit']['calibrated'],
        generic_hit=gh_habit, calibrated_hit=ch_habit,
        herb_states=herb_states)

    ls = mk_fits.get('leaf_shape', {})
    q_ls = ls.get('mk1_q')
    states_ls = ls.get('states', [])
    n_ls = ls.get('n', 0)
    if n_ls < 8:
        regime = f'提取不足悬置（shape {n_ls} 可判）'
        gh = ch = None
    elif q_ls is not None:
        regime = f'剧目 q={q_ls}（{len(states_ls)} 态 {states_ls}）'
        gh = len(states_ls) >= 3
        ch = len(states_ls) >= 5
    else:
        regime = f'单态 {states_ls}'
        gh = False
        ch = False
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
            gh = True
            ch = True
        elif fit.get('ou_wins'):
            regime = f'OU（α={fit["alpha_hat"]:.3g}）'
            gh = True
            ch = (tname == 'logL')
        else:
            regime = f'BM（λ={lam:.2f}）'
            gh = True
            ch = (tname == 'logL')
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
               if g == n_ev else f'真盲评失配（generic {g}/{n_ev}）')

    out = dict(date='2026-10-16',
               test='族2检37 真盲评第卅七属 Euphorbia 大戟属（EUPHORBIACEAE 首属）',
               n_blocks=len(blocks), n_explicit=len(explicit),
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
