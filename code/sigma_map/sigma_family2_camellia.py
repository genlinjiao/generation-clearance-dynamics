#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_camellia.py — 族2检4：Camellia 山茶属双预测集对照。"""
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/Theaceae.pdf'
FREEZE = os.path.join(_HERE, 'sigma_family2_camellia_freeze.json')
TARGET_N = 30


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    titles = [(m.start(), m.group(1), m.group(2))
              for m in re.finditer(r'(?m)^(\d{1,3})\.\s+Camellia\s+'
                                   r'([a-z][a-z\-]+)\b', text)]
    blocks = []
    for (pos, num, epi), (nxt, _, _) in zip(titles, titles[1:] + [(len(text), '', '')]):
        block = text[pos:nxt]
        m = re.match(r'(\d+)\.\s+Camellia\s+([a-z][a-z\-]+)\b'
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
    if re.search(r'\bepiphyt', block, re.I):
        t['habit'] = 'epiphyte'
    elif re.search(r'^\s*Trees?\b', head, re.I) or re.search(r'\btrees?\b',
                                                             head[:140], re.I):
        t['habit'] = 'tree'
    elif re.search(r'\bShrubs?\b', head, re.I):
        t['habit'] = 'shrub'
    if re.search(r'\bcapsul', block, re.I):
        t['fruit'] = 'capsule'
    m = re.search(r'leaf blade[^.;]*?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                  r'(\d+(?:\.\d+)?)\s*×', block, re.I)
    if not m:
        m = re.search(r'leaves[^.;]*?(\d+(?:\.\d+)?)\s*[–—-]\s*'
                      r'(\d+(?:\.\d+)?)\s*×', block, re.I)
    if m:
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
                   'oblanceolate', 'orbicular', 'linear']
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

    import warnings
    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())
    for r in recs:
        tip = 'camellia_' + r['epithet']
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
            from phase_h_discrete import fit_mk1, mk_loglik, build_Q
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

    # ---- 双预测集对照（冻结预测驱动判定）----
    # 观察 regime 归类（先例口径同 Ilex/Rubus/Salix/Pyrus）：
    #   离散 Mk1: q>=0.05 剧目 / q<0.05 慢转≈守恒 / 单态=宪章级不变
    #   连续: λ>=0.9 conserved / OU 定向回拖 / white_noise / BM —— 均非守恒
    def regime_of(key):
        fit = fits.get(key, {})
        if 'states' in fit and len(fit.get('states', [])) < 2:
            return '单态（无变异）'
        q = fit.get('mk1_q')
        if q is not None:
            states = fit.get('states', [])
            if len(states) < 2:
                return '单态（无变异）'
            lab = '剧目' if q >= 0.05 else '守恒级（慢转换）'
            return f'{lab} Mk1 q={q}（{fit.get("n", "?")} 个，'                    f'{states[0]} 主导 {max(fit.get("counts", {}).values() or [0])}'                    f'/{fit.get("n", "?")}）'
        lam = fit.get('lambda_hat')
        alpha = fit.get('alpha_hat')
        if lam is None:
            return None
        if lam >= 0.9:
            return f'conserved（λ={lam:.2f}）'
        wins = fit.get('ou_wins')
        if wins and (alpha or 0) > 30:
            return f'white_noise（α={alpha:.3g} 触顶）'
        if wins:
            return f'OU 定向回拖（α={alpha:.3g}）'
        return f'BM 漂移（λ={lam:.2f}）'

    def is_conserved(reg):
        return bool(reg) and (reg.startswith('conserved') or
                              reg.startswith('单态') or
                              reg.startswith('守恒级'))

    g_pred = frozen['generic_template']
    c_pred = frozen['calibrated_camellia']

    def hit_of(pred, reg):
        if reg is None:
            return None
        p_cons = ('宪章' in pred) or ('守恒' in pred and '非守恒' not in pred)
        return is_conserved(reg) == p_cons

    judged = {}
    for trait in ('fruit_type', 'habit', 'leaf_shape', 'logL', 'logH'):
        key = {'fruit_type': 'fruit'}.get(trait, trait)
        reg = regime_of(key)
        judged[trait] = dict(
            regime=reg,
            generic=g_pred.get(trait), calibrated=c_pred.get(trait),
            generic_hit=hit_of(g_pred.get(trait, ''), reg),
            calibrated_hit=hit_of(c_pred.get(trait, ''), reg))

    # ---- verdict_rule 执行（冻结预登记规则照录）----
    ls = judged['leaf_shape']
    if ls['calibrated_hit'] and not ls['generic_hit']:
        verdict = '属级校准提升命中率成立（校准命中而通用失配）'
    elif ls['generic_hit'] and not ls['calibrated_hit']:
        verdict = '校准过度修正（通用命中而校准失配）'
    elif ls['generic_hit'] and ls['calibrated_hit']:
        verdict = '校准无增益（两集同中）'
    else:
        verdict = '两集同失（诚实记录）'
    n5 = len(judged)
    g_n = sum(1 for v in judged.values() if v['generic_hit'])
    c_n = sum(1 for v in judged.values() if v['calibrated_hit'])
    summary = dict(verdict_leaf_shape=verdict,
                   generic_hits=f'{g_n}/{n5}', calibrated_hits=f'{c_n}/{n5}')

    out = dict(date='2026-10-12',
               test='族2检4 属级校准对照实验（Camellia 山茶属）',
               n_sample=len(sample),
               judged=judged, summary=summary, fits=fits,
               species=[r['epithet'] for r in sample])
    path = os.path.join(_HERE, 'sigma_family2_camellia_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False,
              indent=1)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    sys.exit(main())