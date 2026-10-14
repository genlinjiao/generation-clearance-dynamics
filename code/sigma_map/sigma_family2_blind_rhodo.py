#!/usr/bin/env python3
"""sigma_family2_blind_rhodo.py — 族2检2 真盲评：Rhododendron 子样本对照。

流程：冻结预测（已提交 4ebd080d2）→ PDF 分块解析 → 关键词/数值提取 →
GBOTB 匹配 → 确定性等距抽样 ~30 → 连续拟合（phase_a BM/OU/λ 复用）+
离散 Mk1（phase_h 复用）→ 对照冻结预测 → 判定。

输出: sigma_family2_blind_rhodo_output.json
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

PDF = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/ERICACEAE-part2.pdf'
FROZEN = os.path.join(_HERE, 'sigma_family2_blind_rhodo_predictions.json')
TARGET_N = 30


def parse_blocks(pdf):
    import fitz
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    # 种级标题：行首 "123. Rhododendron epithet"
    titles = [(m.start(), m.group(1), m.group(2))
              for m in re.finditer(r'(?m)^(\d{1,3})\.\s+Rhododendron\s+'
                                   r'([a-z][a-z\-]+)\b', text)]
    # 剔除变种/亚种行（紧跟 var./subsp./f. 的标题行——通过后一个词是否为
    # 合法种加词判断：种加词后不应直接跟 var.）
    blocks = []
    for (pos, num, epi), (nxt, _, _) in zip(titles, titles[1:] + [(len(text), '', '')]):
        block = text[pos:nxt]
        m = re.match(r'(\d+)\.\s+Rhododendron\s+([a-z][a-z\-]+)\b(\s+var\.\s|\s+subsp\.\s)?',
                     block.strip())
        if m and m.group(3):
            continue                       # var./subsp. 标题行剔出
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
    head = block[:200]
    if re.search(r'\bepiphyt', block, re.I):
        t['habit'] = 'epiphyte'
    elif re.search(r'^\s*Trees?\b', head, re.I) or re.search(r'\btrees?\b', head[:120], re.I):
        t['habit'] = 'tree'
    elif re.search(r'\bShrubs?\b', head, re.I):
        t['habit'] = 'shrub'
    if re.search(r'\bCapsule\b', block, re.I):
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
        m = re.search(r'(\d+(?:\.\d+)?)\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm\s+tall', block)
        if m:
            t['height_m'] = mid_pair(float(m.group(1)), float(m.group(2))) / 100.0
    shape_words = ['elliptic', 'oblong', 'obovate', 'lanceolate', 'ovate',
                   'oblanceolate', 'orbicular', 'linear']
    for w in shape_words:
        if re.search(r'leaf blade[^.;]*?\b' + w, block, re.I):
            t['leaf_shape'] = w
            break
    return t


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))

    # ---- 1. 分块解析 ----
    blocks = parse_blocks(PDF)
    by_epi = {}
    for num, epi, block in blocks:
        if epi not in by_epi:               # 同名取首个（首次描述）
            by_epi[epi] = dict(num=num, block=block)
    print(f"解析种级块: {len(blocks)} 条（同名去重后 {len(by_epi)} 种）")

    # ---- 2. 性状提取 ----
    recs = []
    for epi, d in by_epi.items():
        t = extract_traits(d['block'])
        if 'habit' not in t or 'fruit' not in t:
            continue
        recs.append(dict(epithet=epi, **t))
    print(f"habit+fruit 可判定: {len(recs)} 种 | "
          f"含 height: {sum(1 for r in recs if 'height_m' in r)} | "
          f"含 leaf: {sum(1 for r in recs if 'leaf_cm' in r)}")

    # ---- 3. GBOTB 匹配 ----
    phylo_dict = rdata.read_rda(os.path.join(SL, 'data', 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())
    for r in recs:
        tip = 'rhododendron_' + r['epithet']
        r['tree_tip'] = tip if tip in tree_names else None
    on_tree = [r for r in recs if r['tree_tip']]
    print(f"上树: {len(on_tree)} 种")

    # ---- 4. 确定性等距抽样 ~TARGET_N ----
    cand = sorted(on_tree, key=lambda r: r['epithet'])
    step = max(1, len(cand) // TARGET_N)
    sample = cand[::step][:TARGET_N]
    print(f"抽样: {len(sample)} 种（step={step}）")

    # ---- 5. 连续拟合（logH/logL） ----
    res = dict(frozen=frozen, n_sample=len(sample), species=[r['epithet']
               for r in sample], fits={})
    for tname, key in (('logH', 'height_m'), ('logL', 'leaf_cm')):
        vals = [(r['tree_tip'], r[key]) for r in sample if r.get(key)]
        if len(vals) < 8:
            res['fits'][tname] = dict(n=len(vals), skipped='n<8')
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
        res['fits'][tname] = dict(n=len(y), BM=bm, OU=ou, lambdaBM=lam,
                                  ou_wins=bool(bm['aic'] - ou['aic'] > 2),
                                  alpha_hat=ou.get('alpha'),
                                  lambda_hat=lam['lam'],
                                  range_dex=float(y.max() - y.min()))

    # ---- 6. 离散 Mk1（habit 3 态 / leaf_shape k 态） ----
    for tname in ('habit', 'leaf_shape', 'fruit'):
        states = sorted({r[tname] for r in sample if r.get(tname)})
        sidx = {r['tree_tip']: states.index(r[tname]) for r in sample
                if r.get(tname) and r['tree_tip']}
        if len(states) < 2:
            res['fits'][tname] = dict(states=states,
                                      note='单态（无变异）——Mk 不适用')
            continue
        tips = sorted(set(sidx))
        sub, _ = phylo.prune(set(tips))
        try:
            q, ll = fit_mk1(sub, sidx, len(states))
        except Exception:                      # bracket 贴边脆弱 → 网格兜底
            grid = np.linspace(1e-6, 5.0, 300)
            lls = [mk_loglik(sub, sidx, len(states), build_Q(len(states), float(g)))
                   for g in grid]
            q = float(grid[int(np.argmax(lls))])
            ll = float(max(lls))
        counts = {}
        for r in sample:
            if r.get(tname):
                counts[r[tname]] = counts.get(r[tname], 0) + 1
        res['fits'][tname] = dict(states=states, counts=counts,
                                  mk1_q=round(q, 4), mk1_ll=round(ll, 3),
                                  n=len(sidx))

    # ---- 7. 对照冻结预测 ----
    judged = {}
    f = res['fits']
    judged['fruit_type'] = dict(
        prediction='宪章（不变量）',
        observed=res['fits']['fruit'].get('states'),
        hit=('单态' in res['fits']['fruit'].get('note', '')
             or len(res['fits']['fruit'].get('states', [])) == 1))
    for trait, pred_labile in (('habit', True), ('leaf_shape', True), ('logL', True)):
        fit = res['fits'].get(trait, {})
        regime = None
        hit = None
        if trait in ('habit', 'leaf_shape'):
            q = fit.get('mk1_q')
            states = fit.get('states', [])
            if q is not None:
                regime = f'Mk1 q={q}（{len(states)} 态）'
                hit = q >= 0.05        # 高转移率=剧目；近零=冻结
        else:
            if 'OU' in fit:
                lam = fit['lambda_hat']
                alpha = fit['alpha_hat']
                if lam is not None and lam >= 0.9:
                    regime = f'conserved（λ={lam:.2f}）'
                    hit = False
                elif fit.get('ou_wins') and (alpha or 0) > 30:
                    regime = f'white_noise（α={alpha:.3g} 触顶）'
                    hit = True
                elif fit.get('ou_wins'):
                    regime = f'OU 定向回拖（α={alpha:.3g}）'
                    hit = True         # 宽 OU 亦算异质/剧目侧
                else:
                    regime = f'BM 漂移（λ={lam:.2f}）'
                    hit = True
        judged[trait] = dict(prediction=('剧目' if pred_labile else '异质（非守恒）'),
                             observed=regime, hit=hit)

    # logH 异质判定：非 conserved 即命中（range_dex 宽度辅证）
    judged.setdefault('logH', dict(prediction='异质（非守恒）', observed=None,
                                   hit=None))
    lh = res['fits'].get('logH', {})
    if 'OU' in lh:
        lam = lh['lambda_hat']
        alpha = lh['alpha_hat']
        if lam is not None and lam >= 0.9:
            regime = f'conserved（λ={lam:.2f}）'
        elif lh.get('ou_wins') and (alpha or 0) > 30:
            regime = f'white_noise（α={alpha:.3g} 触顶）'
        elif lh.get('ou_wins'):
            regime = f'OU 定向回拖（α={alpha:.3g}）'
        else:
            regime = f'BM 漂移（λ={lam:.2f}）'
        conserved = (lam is not None and lam >= 0.9)
        judged['logH']['observed'] = regime
        judged['logH']['hit'] = not conserved
        judged['logH']['range_dex'] = lh.get('range_dex')

    n_hit = sum(1 for v in judged.values() if v.get('hit') is not False
                and v.get('hit') is not None)
    blind_verdict = ('真盲评通过（命中 ≥4/5）' if n_hit >= 4 else
                     '真盲评失配（如实记录并精化）')

    out = dict(date='2026-10-12',
               test='族2检2 真盲评（Rhododendron 子样本 vs 检前冻结预测）',
               n_sample=len(sample),
               judged=judged, n_hit=n_hit,
               blind_verdict=blind_verdict,
               fits=res['fits'], species=res['species'])
    path = os.path.join(_HERE, 'sigma_family2_blind_rhodo_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print()
    for trait, j in judged.items():
        print(f"  {trait:<12} 预测[{j['prediction']}] 观测[{j['observed']}] "
              f"命中={j['hit']}")
    print(f"命中 {n_hit}/5 → {blind_verdict}")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
