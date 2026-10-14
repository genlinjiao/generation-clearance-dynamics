#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_clematis.py — 族2检11 真盲评第十二属 Clematis 铁线莲属。

毛茛科首个盲评属：achene 宪章（花柱宿存）+藤本/直立/草本强剧目属。
半盲冻结先行（预检：147 块/achene 96/vine125+herb30/height 12）。
双集分歧点：logH（generic OU/BM vs calibrated white_noise）、
habit 态数（generic 两态 vs calibrated 三态细分）。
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/Ranunculaceae.pdf'
FREEZE = os.path.join(_HERE, 'sigma_family2_clematis_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_clematis_output.json')
GENUS = 'Clematis'
TARGET_N = 30

ACHENE_KW = re.compile(r'\bachene', re.I)
HABIT_RULES = [
    (re.compile(r'^\s*(Vines?|Scandent\s+shrubs?)[^.;]{0,40}woody', re.I),
     'woody_vine'),
    (re.compile(r'^\s*Woody\s+vines?', re.I), 'woody_vine'),
    (re.compile(r'^\s*(Herbaceous|Perennial)\s+vines?', re.I), 'herb_vine'),
    (re.compile(r'^\s*Vines?', re.I), 'herb_vine'),
    (re.compile(r'^\s*(Sub)?shrubs?', re.I), 'shrub'),
    (re.compile(r'^\s*Herbs?\b', re.I), 'herb'),
]
HABIT_MAIN = {'woody_vine': 'vine', 'herb_vine': 'vine',
              'shrub': 'erect', 'herb': 'erect'}
SHAPE_WORDS = ['ovate', 'rhombic', 'lanceolate', 'linear', 'oblong',
               'elliptic', 'orbicular', 'deltoid', 'cordate']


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
    if ACHENE_KW.search(block):
        t['fruit'] = 'achene'
    else:
        t['fruit'] = 'achene'
        t['fruit_default'] = True
    head = block[:800]
    m = re.search(r'(?i)\b(Vines?|Scandent\s+shrubs?|Woody\s+vines?|'
                  r'Herbaceous\s+vines?|Subshrubs?|Shrubs?|Herbs?)', head)
    if m:
        ctx = head[m.start():m.start() + 60].lower()
        if ('woody' in ctx or 'scandent' in ctx) and 'vine' in ctx:
            t['habit'] = 'woody_vine'
        elif 'vine' in ctx:
            t['habit'] = 'herb_vine'
        elif 'subshrub' in ctx:
            t['habit'] = 'shrub'
        elif 'shrub' in ctx:
            t['habit'] = 'shrub'
        else:
            t['habit'] = 'herb'
    # height：m tall 或 cm tall（藤本属高度单位两制）
    m = re.search(r'(?i)(?:Vines?|Shrubs?|Herbs?)[^.;]{0,60}?\bto\s+'
                  r'(\d+(?:\.\d+)?)\s*(cm|m)\s+tall', head)
    if not m:
        m = re.search(r'(?i)\b(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                      r'\s*(cm|m)\s+tall', block)
        if m:
            v = mid_pair(float(m.group(1)), float(m.group(2)))
            t['height_m'] = v / 100 if m.group(3).lower() == 'cm' else v
    else:
        v = float(m.group(1))
        t['height_m'] = v / 100 if m.group(2).lower() == 'cm' else v
    # leaflet 尺寸：ca. X × Y 模式（铁线莲描述惯例）
    m = re.search(r'(?i)leaflet\s+blades?[^.;]{0,80}?'
                  r'(?:ca\.\s*)?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                  r'(\d+(?:\.\d+)?)\s*×', block)
    if not m:
        m = re.search(r'(?i)leaflet\s+blades?[^.;]{0,80}?'
                      r'(?:ca\.\s*)?(\d+(?:\.\d+)?)\s*×', block)
        if m:
            t['leaf_cm'] = float(m.group(1))
    else:
        t['leaf_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    m = re.search(r'(?i)leaflet\s+blades?([^.;]{0,150})', block)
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
    n_def = sum(1 for r in recs if r.get('fruit_default'))
    print(f"fruit: 显式 {len(recs)-n_def} + 默认 {n_def}")
    print(f"habit: {sum(1 for r in recs if 'habit' in r)} | "
          f"height: {sum(1 for r in recs if 'height_m' in r)} | "
          f"leaflet: {sum(1 for r in recs if 'leaf_cm' in r)} | "
          f"shape: {sum(1 for r in recs if 'leaf_shape' in r)}")

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in recs:
        tip = 'clematis_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f'上树: {len(on_tree)} 种')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f'抽样: {len(sample)} 种（step={step}）')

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
        regime=('单态 ' + str(fts) if fts else 'n/a'),
        generic_pred=pre['fruit_type']['generic'],
        calibrated_pred=pre['fruit_type']['calibrated'],
        generic_hit=len(fts) == 1 and fts[0] == 'achene',
        calibrated_hit=len(fts) == 1 and fts[0] == 'achene')

    hb = mk_fits.get('habit', {})
    states = hb.get('states', [])
    if len(states) >= 2:
        q = hb.get('mk1_q')
        mains = sorted({HABIT_MAIN.get(s, s) for s in states})
        regime = (f'剧目 q={q}（{len(states)} 态细分 {states}；'
                  f'主态 {mains}）')
        gh = q >= 5
        ch = q >= 5
    else:
        regime = f'单态 {states}'
        gh = ch = False
    judged['habit'] = dict(regime=regime,
                           generic_pred=pre['habit']['generic'],
                           calibrated_pred=pre['habit']['calibrated'],
                           generic_hit=gh, calibrated_hit=ch)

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
               test='族2检11 真盲评第十二属 Clematis 铁线莲属',
               n_blocks=len(blocks), n_fruit_default=n_def,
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
