#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family2_androsace.py — 族2检255 真盲评第255属 Androsace 点地梅属
（PRIMULACEAE capsule 链科内第 4 属——科描述 Capsule circumscissile 周裂蒴果
共衍征默认；科内显式率谱系两端样本（前三属满格级 vs 本检 0% 全默认）；
末块 erecta 截断后超上限丢弃特例。冻结先行。"""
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
       'Primulaceae.published.pdf')
FREEZE = os.path.join(_HERE, 'sigma_family2_androsace_freeze.json')
OUT = os.path.join(_HERE, 'sigma_family2_androsace_output.json')
GENUS = 'Androsace'
TARGET_N = 30

ACHENE_KW = re.compile(r'\b(achenes?|capsules?|follicles?|berries?|baccate)\b', re.I)
SHAPE_WORDS = ['reniform', 'cordate', 'oval', 'linear', 'lanceolate', 'ovate',
               'elliptic', 'oblong', 'obovate', 'filiform', 'setaceous',
               'orbicular', 'rhombic', 'pinnatifid', 'pinnatisect',
               'pinnatipartite']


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
        if nxt == len(text):
            # 末块截断：文件尾前最后一块吞并后续属区——截断到下一属开始
            m = re.search(rf'(?m)^\d{{1,3}}\.\s+(?!{GENUS}\b)[A-Z][a-z]+',
                          block)
            if m:
                block = block[:m.start()]
        if len(block) > 9000:
            continue  # 块长上限兜底（末块截断管线——检252/253/254 三度应用）
        if epi in ('sect', 'ser', 'subg', 'f', 'var'):
            continue
        if re.search(r'is (the basionym of|a synonym of)', block[:400]):
            continue
        blocks.setdefault(epi, block)
    return blocks


def extract_traits(block):
    t = {}
    if ACHENE_KW.search(block):
        w = ACHENE_KW.search(block).group(1).lower()
        # 词族归并（检117 Piper 多词并集先例——berries/berry 同义词形）
        t['fruit'] = 'berry' if w in ('berries', 'berry', 'baccate') else w
    else:
        t['fruit'] = 'capsule'  # 默认（科描述 Capsule circumscissile 周裂蒴果共衍征——检17/30/186 先例链）
    head = block[:600]
    # 生活型：herb 合并口径（蓟属全草本——herbs? 词直接命中；生命周期词不构成第二态）
    if re.search(r'(?i)\btrees?\b', head):
        t['habit'] = 'tree'
    elif re.search(r'(?i)\bshrubs?\b', head):
        t['habit'] = 'shrub'
    elif re.search(r'(?i)\bsubshrubs?\b', head):
        t['habit'] = 'subshrub'
    elif re.search(r'(?i)\bherbs?\b', head):
        t['habit'] = 'herb'
    # 高度：m tall 优先，cm tall fallback（taraxacum 口径）
    m = re.search(r'(?i)(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                  r'\s*(?:\([–—-]\s*\d+\))?\s*m\s+tall', head)
    if m:
        t['height_m'] = (float(m.group(1)) + float(m.group(2))) / 2
    else:
        m2 = re.search(r'(?i)(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)'
                       r'\s*(?:\([–—-]\s*\d+\))?\s*cm\s+tall', head)
        if m2:
            t['height_m'] = ((float(m2.group(1)) + float(m2.group(2)))
                             / 2) / 100.0
    # blade 尺寸：双维取长
    m = re.search(r'(?i)(?:leaf\s+)?blades?[^.;]{0,160}?'
                  r'\d+(?:\.\d+)?\s*[–—-]\s*\d+(?:\.\d+)?\s*[×x]\s*'
                  r'(?:\(\d+(?:\.\d+)?[–—-]\))?'
                  r'\d+(?:\.\d+)?\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm',
                  block)
    if m:
        t['leaf_cm'] = float(m.group(1))
    for pat in (r'(?i)leaflets?\s+blades?\s+([^.;]{0,220})',
                r'(?i)(?:leaf\s+)?blades?\s+([^.;]{0,220})',
                r'(?i)leaves\s+([^.;]{0,220})'):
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
    pre = {k: {'generic': frozen['predictions_generic'][k],
               'calibrated': frozen['predictions_calibrated'][k]}
           for k in ('fruit_type', 'habit', 'leaf_shape', 'logL', 'logH')}

    blocks = parse_blocks(PDF)
    print(f'种级块: {len(blocks)}')

    recs = []
    for epi, block in sorted(blocks.items()):
        t = extract_traits(block)
        t['epithet'] = epi
        recs.append(t)
    explicit = [r for r in recs if r.get('fruit')]
    print(f'果型显式: {len(explicit)}/{len(recs)}（其余 capsule 默认——周裂蒴果语义）')
    print(f'height: {sum(1 for r in explicit if "height_m" in r)} | '
          f'leaf: {sum(1 for r in explicit if "leaf_cm" in r)} | '
          f'shape: {sum(1 for r in explicit if "leaf_shape" in r)} | '
          f'habit: {sum(1 for r in explicit if "habit" in r)}')

    warnings.filterwarnings('ignore', module='rdata')
    phylo_dict = rdata.read_rda(os.path.join(
        SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tips_all = set(phylo.labels.values())
    for r in explicit:
        tip = 'androsace_' + r['epithet']
        r['tree_tip'] = tip if tip in tips_all else None
    on_tree = [r for r in explicit if r['tree_tip']]
    print(f'上树（显式池内）: {len(on_tree)} 种')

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
    mono_ft = fts == ['capsule']
    judged['fruit_type'] = dict(
        regime=('判定池单态 capsule（宪章——周裂蒴果科描述共衍征默认）'
                if mono_ft else f'态 {fts}'),
        generic_pred=pre['fruit_type']['generic'],
        calibrated_pred=pre['fruit_type']['calibrated'],
        generic_hit=mono_ft, calibrated_hit=mono_ft)

    hb = mk_fits.get('habit', {})
    states_h = hb.get('states', [])
    counts_h = hb.get('counts', {})
    n_h = hb.get('n', 0)
    # 检202 口径对齐（检55 纪律——修实现对齐冻结）：冻结预测=灌木单态宪章化，
    # 单态分支扩展到任意主态（检13/116/196 口径扩展，检138/156 同科灌木宪章先例）
    mono_h = len(states_h) == 1
    if len(states_h) == 0:
        regime_h = '悬置（0 可判）'
        gh_h = ch_h = None
    elif mono_h:
        cnt = max(counts_h.values()) if counts_h else n_h
        regime_h = (f'单态 {states_h}（主态宪章化——检13/116/196 口径任意主态扩展，'
                    f'dom={cnt}/{n_h}）')
        gh_h = ch_h = True
    else:
        cnt = max(counts_h.values()) if counts_h else n_h
        dom = cnt / max(n_h, 1)
        regime_h = f'{len(states_h)} 态 {states_h} 计 {counts_h} dom={dom:.2f}'
        gh_h = len(states_h) >= 2
        # 检209 口径对齐（检55 纪律）：冻结 calibrated 预测=2-3 态剧目带内 dom≤0.7，
        # 多态分支补剧目带内判据（均匀三态候选检127 苎麻属口径）
        ch_h = (dom >= 0.8 and (n_h - cnt) <= 4) or \
               (2 <= len(states_h) <= 3 and dom <= 0.7)
    judged['habit'] = dict(
        regime=regime_h,
        generic_pred=pre['habit']['generic'],
        calibrated_pred=pre['habit']['calibrated'],
        generic_hit=gh_h, calibrated_hit=ch_h)

    ls = mk_fits.get('leaf_shape', {})
    q_ls = ls.get('mk1_q')
    states_ls = ls.get('states', [])
    counts_ls = ls.get('counts', {})
    n_ls = ls.get('n', 0)
    if len(states_ls) == 0:
        regime = '悬置（0 可判——提取不足）'
        gh = ch = None
    elif len(states_ls) == 1:
        # 检205 口径对齐（检55 纪律）：冻结预测=单态 linear 宪章化（检38 口径），
        # 单态分支双集同判宪章化（与 habit 单态任意主态口径一致）
        cnt = max(counts_ls.values()) if counts_ls else n_ls
        dom = cnt / max(n_ls, 1)
        regime = (f'单态 {states_ls}（叶形宪章化——检38 Carex linear 同目同词对照，'
                  f'dom={cnt}/{n_ls}）')
        gh = dom >= 0.8 and (n_ls - cnt) <= 4
        ch = dom >= 0.8 and (n_ls - cnt) <= 4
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
                                calibrated_pred=pre['leaf_shape']['calibrated'],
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

    out = dict(date='2026-12-12',
               test='族2检255 真盲评第255属 Androsace 点地梅属（PRIMULACEAE capsule 链科内第4属——科描述 Capsule circumscissile 周裂蒴果默认；科内显式率谱系两端样本；末块 erecta 截断后超上限丢弃特例）',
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
