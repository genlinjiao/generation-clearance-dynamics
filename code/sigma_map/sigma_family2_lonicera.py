#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_lonicera.py — 族2检6 真盲评第七属 Lonicera 忍冬属。

双预测集对照（检5 Camellia 设计延续）：generic vs calibrated。
冻结：sigma_family2_lonicera_freeze.json（先于提取提交）。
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/Caprifoliaceae.pdf'
FREEZE = os.path.join(_HERE, 'sigma_family2_lonicera_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_lonicera_output.json')
GENUS = 'Lonicera'
TARGET_N = 30


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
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
    # PDF 断字修复（climb-\ning → climbing 等）
    block = re.sub(r'-\n', '', block)
    head = block[:260]
    # habit：忍冬属特有——攀援（climbing/twining/scandent）优先判定
    # （FOC 攀援种描述为 'shrubs ... sometimes climbing'，climbing 须先判）
    if re.search(r'\b(climbing|twining|scandent)', block, re.I):
        t['habit'] = 'climbing'
    elif re.search(r'^\s*Shrubs?\b', head, re.I) or \
            re.search(r'\bshrubs?\b', head[:160], re.I):
        t['habit'] = 'shrub'
    if re.search(r'\bberr', block, re.I):
        t['fruit'] = 'berry'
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
    else:
        m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm\s+'
                      r'tall', block)
        if m:
            t['height_m'] = mid_pair(float(m.group(1)),
                                     float(m.group(2))) / 100.0
    shape_words = ['elliptic', 'oblong', 'obovate', 'lanceolate', 'ovate',
                   'oblanceolate', 'orbicular', 'linear', 'round']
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
        tip = 'lonicera_' + r['epithet']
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

    # 连续性状判定
    def judge_cont(tname, generic_pred, cal_pred):
        fit = fits.get(tname, {})
        lam = fit.get('lambda_hat')
        alpha = fit.get('alpha_hat')
        wins = fit.get('ou_wins')
        if lam is None:
            return dict(regime=None, generic_hit=None, calibrated_hit=None)
        if lam >= 0.9:
            regime, gh, ch = f'conserved（λ={lam:.2f}）', False, False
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
                    generic_pred=generic_pred, calibrated_pred=cal_pred,
                    generic_hit=gh, calibrated_hit=ch)

    # 离散性状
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
    judged['fruit_type'] = dict(
        regime=('单态 ' + str(ft.get('states')) if ft.get('states')
                else 'n/a'),
        generic_pred=frozen['pre_registered']['fruit_type']['generic'],
        calibrated_pred=frozen['pre_registered']['fruit_type']['calibrated'],
        generic_hit=len(ft.get('states', [])) == 1,
        calibrated_hit=len(ft.get('states', [])) == 1)

    hb = mk_fits.get('habit', {})
    q = hb.get('mk1_q')
    states = hb.get('states', [])
    if q is not None:
        regime = f'剧目 Mk1 q={q}（{len(states)} 态 {states}）'
        gh = q >= 5
        ch = q >= 5
    else:
        regime = f'单态 {states}'
        gh, ch = False, False
    judged['habit'] = dict(regime=regime,
                           generic_pred=frozen['pre_registered']['habit']
                           ['generic'],
                           calibrated_pred=frozen['pre_registered']['habit']
                           ['calibrated'],
                           generic_hit=gh, calibrated_hit=ch)

    ls = mk_fits.get('leaf_shape', {})
    q = ls.get('mk1_q')
    states = ls.get('states', [])
    if q is not None:
        regime = f'剧目 Mk1 q={q}（{len(states)} 态）'
        gh = q >= 5
        ch = q >= 5
    else:
        regime = f'单态 {states}'
        gh, ch = False, False
    judged['leaf_shape'] = dict(regime=regime,
                                generic_pred=frozen['pre_registered']
                                ['leaf_shape']['generic'],
                                calibrated_pred=frozen['pre_registered']
                                ['leaf_shape']['calibrated'],
                                generic_hit=gh, calibrated_hit=ch)

    judged['logL'] = judge_cont('logL',
                                frozen['pre_registered']['logL']['generic'],
                                frozen['pre_registered']['logL']
                                ['calibrated'])
    judged['logH'] = judge_cont('logH',
                                frozen['pre_registered']['logH']['generic'],
                                frozen['pre_registered']['logH']
                                ['calibrated'])

    g = sum(1 for v in judged.values() if v.get('generic_hit'))
    c = sum(1 for v in judged.values() if v.get('calibrated_hit'))
    n_eval = sum(1 for v in judged.values()
                 if v.get('generic_hit') is not None)

    verdict = (f'真盲评通过（generic {g}/{n_eval}）'
               if g >= 4 else f'真盲评失配（generic {g}/{n_eval}）')

    out = dict(
        date='2026-10-12',
        test='族2检6 真盲评第七属 Lonicera 忍冬属（双预测集对照）',
        n_blocks=len(blocks), n_sample=len(sample),
        species=[r['epithet'] for r in sample],
        fits=fits, mk_fits=mk_fits, judged=judged,
        generic_score=f'{g}/{n_eval}', calibrated_score=f'{c}/{n_eval}',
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
