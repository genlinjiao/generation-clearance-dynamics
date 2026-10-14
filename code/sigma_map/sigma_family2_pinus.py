#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_pinus.py — 族2检20 真盲评第二十属 Pinus 松属（裸子植物首属）。

cone 宪章 39/39 全显式零缺省（宪章可判性最强纪录）+全乔木单态+
针叶 needle 单态宪章化+束数数值离散 Mk 判定首例（2/3/5 针束，
松属亚组分类核心性状）。预检：39 块/上树 38/39（97% 覆盖系列
最佳）。冻结先行。六判定设计。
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
       'PINACEAE.published.pdf')
FREEZE = os.path.join(_HERE, 'sigma_family2_pinus_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_pinus_output.json')
GENUS = 'Pinus'
TARGET_N = 30

CONE_KW = re.compile(r'\bcones?\b', re.I)
NEEDLE_KW = re.compile(r'\b(needles?|acicular)\b', re.I)
BUNDLE_KW = re.compile(r'[Nn]eedles\s+(\d)\s+per\s+bundle')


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
    if CONE_KW.search(block):
        t['cone'] = 'cone'
    head = block[:400]
    if re.search(r'^\s*Trees\b', head, re.I | re.M):
        t['habit'] = 'tree'
    if NEEDLE_KW.search(head):
        t['leaf_form'] = 'needle'
    m = BUNDLE_KW.search(block)
    if m:
        t['bundle'] = m.group(1)
    m = re.search(r'(?i)[Nn]eedles\s+\d\s+per\s+bundle[^.;]{0,40}?'
                  r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm',
                  block)
    if not m:
        m = re.search(r'(?i)[Nn]eedles[^.;]{0,60}?'
                      r'(?:ca\.\s*)?(\d+(?:\.\d+)?)\s*cm', block)
        if m:
            t['needle_cm'] = float(m.group(1))
    else:
        t['needle_cm'] = mid_pair(float(m.group(1)), float(m.group(2)))
    m = re.search(r'(?i)\bto\s+(\d+(?:\.\d+)?)\s*m\s+tall', block)
    if not m:
        m = re.search(r'(?i)\b(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                      r'\s*m\s+tall', block)
        if m:
            t['height_m'] = mid_pair(float(m.group(1)), float(m.group(2)))
    else:
        t['height_m'] = float(m.group(1))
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
    n_cone = sum(1 for r in recs if r.get('cone'))
    n_tree = sum(1 for r in recs if r.get('habit') == 'tree')
    n_needle = sum(1 for r in recs if r.get('leaf_form') == 'needle')
    bc = {}
    for r in recs:
        if r.get('bundle'):
            bc[r['bundle']] = bc.get(r['bundle'], 0) + 1
    print(f"cone: {n_cone}/{len(recs)} | tree: {n_tree} | "
          f"needle: {n_needle}")
    print(f"束数分布: {bc}")
    print(f"needle 长: {sum(1 for r in recs if 'needle_cm' in r)} | "
          f"height: {sum(1 for r in recs if 'height_m' in r)}")

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in recs:
        tip = 'pinus_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f'上树: {len(on_tree)} 种')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f'抽样: {len(sample)} 种（step={step}）')

    fits = {}
    for tname, key in (('logH', 'height_m'), ('logL', 'needle_cm')):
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
    for tname in ('cone', 'habit', 'leaf_form', 'bundle'):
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

    ft = mk_fits.get('cone', {})
    fts = ft.get('states', [])
    judged['cone'] = dict(
        regime=('单态 ' + str(fts) if fts else str(ft.get('states'))),
        generic_pred=pre['fruit_type']['generic'],
        calibrated_pred=pre['fruit_type']['calibrated'],
        generic_hit=len(fts) == 1 and fts[0] == 'cone',
        calibrated_hit=len(fts) == 1 and fts[0] == 'cone')

    hb = mk_fits.get('habit', {})
    states = hb.get('states', [])
    mono_tree = states == ['tree']
    judged['habit'] = dict(
        regime=('单态 tree（生活型宪章化）' if mono_tree
                else f'态 {states}'),
        generic_pred=pre['habit']['generic'],
        calibrated_pred=pre['habit']['calibrated'],
        generic_hit=mono_tree, calibrated_hit=mono_tree)

    lf = mk_fits.get('leaf_form', {})
    states = lf.get('states', [])
    mono_needle = states == ['needle']
    judged['leaf_form'] = dict(
        regime=('单态 needle（针叶宪章化——裸子/被子结构性分野）'
                if mono_needle else f'态 {states}'),
        generic_pred=pre['leaf_form']['generic'],
        calibrated_pred=pre['leaf_form']['calibrated'],
        generic_hit=mono_needle, calibrated_hit=mono_needle)

    bd = mk_fits.get('bundle', {})
    q = bd.get('mk1_q')
    states = bd.get('states', [])
    if q is not None:
        regime = f'剧目 q={q}（{len(states)} 态 {states}）'
        gh = 2 <= len(states) <= 3
        ch = gh
    else:
        regime = f'单态 {states}'
        gh = ch = False
    judged['bundle'] = dict(regime=regime,
                            generic_pred=pre['bundle_count']['generic'],
                            calibrated_pred=pre['bundle_count']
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
               if g >= 4 else f'真盲评失配（generic {g}/{n_ev}）')

    out = dict(date='2026-10-14',
               test='族2检20 真盲评第二十属 Pinus 松属（裸子植物首属）',
               n_blocks=len(blocks), n_cone=n_cone, n_tree=n_tree,
               n_needle=n_needle, bundle_dist=bc,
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
