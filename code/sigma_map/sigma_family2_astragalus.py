#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_astragalus.py — 族2检104 真盲评第一百零四属 Astragalus
黄芪属（FABACEAE 首属，legume 99.5% 显式；族1×族2 交叉第二例）。
冻结先行。上树 15/399（4% 系列最低档）——连续性状 n 边缘如实声明。
生活型跳过（种级不写）。leaflets 羽状复叶口径新定制。"""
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
       'Fabaceae.pdf')
FREEZE = os.path.join(_HERE, 'sigma_family2_astragalus_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_astragalus_output.json')
GENUS = 'Astragalus'
TIP = 'astragalus_'
TARGET_N = 30

LEGUME_KW = re.compile(r'\blegumes?\b|\bpods?\b', re.I)
SHAPE_WORDS = ['oblanceolate', 'lanceolate', 'linear', 'elliptic',
               'oblong', 'obovate', 'ovate', 'oval', 'rhombic', 'cordate']


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    text = re.sub(r'-\n', '', text)
    titles = [(m.start(), m.group(1))
              for m in re.finditer(rf'(?m)^\d{{1,3}}\.\s+{GENUS}\s+'
                                   rf'([a-z][a-z\-]+)', text)]
    species = [(pos, epi) for pos, epi in titles if epi != 'sect']
    blocks = {}
    for i, (pos, epi) in enumerate(species):
        end = species[i + 1][0] if i + 1 < len(species) \
            else min(pos + 3000, len(text))
        blocks[epi] = text[pos:end]
    return blocks


def extract_traits(block):
    t = {}
    t['fruit'] = 'legume' if LEGUME_KW.search(block) else None
    # height: "X–Y cm tall" 或 "Stems X–Y cm"
    mh = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm\s+tall',
                   block)
    if not mh:
        mh = re.search(r'[Ss]tems?\s+(\d+(?:\.\d+)?)\s*[–—-]\s*'
                       r'(\d+(?:\.\d+)?)\s*cm\b', block)
    if mh:
        lo, hi = float(mh.group(1)), float(mh.group(2))
        if 0 < lo <= hi < 500:
            t['height_cm'] = (lo + hi) / 2
    # leaflets 段（羽状复叶口径）
    mlfl = re.search(r'(?i)leaflets?\s+([^.;]{0,220})', block)
    if mlfl:
        seg = mlfl.group(1)
        best_w, best_pos = None, 10 ** 9
        for w in SHAPE_WORDS:
            mm = re.search(r'\b' + w, seg, re.I)
            if mm and mm.start() < best_pos:
                best_pos, best_w = mm.start(), w
        if best_w:
            t['leaf_shape'] = best_w
        ml = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*'
                       r'[×x]\s*\d+(?:\.\d+)?\s*[–—-]\s*\d+(?:\.\d+)?'
                       r'\s*(mm|cm)\b', seg)
        if ml:
            mid = (float(ml.group(1)) + float(ml.group(2))) / 2
            t['leaf_mm'] = mid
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
    print(f'legume 显式: {len(explicit)}/{len(recs)}')
    print(f'height: {sum(1 for r in explicit if "height_cm" in r)} | '
          f'leaf_mm: {sum(1 for r in explicit if "leaf_mm" in r)} | '
          f'shape: {sum(1 for r in explicit if "leaf_shape" in r)}')

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in explicit:
        tip = TIP + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in explicit if r['tree_tip']]
    print(f'上树（显式池内）: {len(on_tree)} 种')

    cand = sorted(on_tree, key=lambda r: r['epithet'])
    sample = cand[:TARGET_N] if len(cand) <= TARGET_N else \
        cand[::max(1, len(cand) // TARGET_N)][:TARGET_N]
    print(f'抽样: {len(sample)} 种')

    fits = {}
    for tname, key in (('logH', 'height_cm'), ('logL', 'leaf_mm')):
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
    for tname in ('fruit', 'leaf_shape'):
        states = sorted({r[tname] for r in sample if r.get(tname)})
        sidx = {r['tree_tip']: states.index(r[tname]) for r in sample
                if r.get(tname) and r['tree_tip']}
        if len(states) < 2:
            mk_fits[tname] = dict(states=states, n=len(sidx),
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
        generic_hit=len(fts) == 1 and fts[0] == 'legume',
        calibrated_hit=len(fts) == 1 and fts[0] == 'legume')

    # habit: 跳过（种级不写生活型）
    judged['habit'] = dict(regime='跳过（种级不写生活型——属级 '
                                  'autapomorphy，检6/38/56/59/60 先例）',
                           generic_pred=pre['habit']['generic'],
                           calibrated_pred=pre['habit']['calibrated'],
                           generic_hit=None, calibrated_hit=None)

    ls = mk_fits.get('leaf_shape', {})
    q_ls = ls.get('mk1_q')
    states_ls = ls.get('states', [])
    n_ls = ls.get('n', 0)
    if n_ls < 8:
        regime = f'提取不足悬置（shape {n_ls} 可判）'
        gh = ch = None
    elif len(states_ls) == 1:
        regime = f'单态 {states_ls}（叶形宪章化候选）'
        gh = False
        ch = False
    elif q_ls is not None:
        regime = f'剧目 q={q_ls}（{len(states_ls)} 态 {states_ls}）'
        gh = len(states_ls) >= 3
        ch = 3 <= len(states_ls) <= 6
    else:
        regime = f'{len(states_ls)} 态 {states_ls}'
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
            regime = (f'悬置（{fit.get("skipped", "n<8")}）'
                      if fit else '悬置（不可判）')
            return dict(regime=regime, generic_hit=None,
                        calibrated_hit=None)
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
               if g == n_ev else f'真盲评失配（generic {g}/{n_ev}）')

    out = dict(date='2026-11-30',
               test='族2检104 真盲评第一百零四属 Astragalus 黄芪属'
                    '（FABACEAE 首属——族1×族2 交叉第二例）',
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
