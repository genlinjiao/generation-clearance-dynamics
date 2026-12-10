#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""_scan250b.py — 族2检250 二级细化：前列候选判定池预检。
对 _scan250.json 前列候选做 trait 提取预检（fruit 显式/属级默认、habit、
height、leaf_cm、leaf_shape），统计判定池（fruit 可判 ∩ 上树）与四性状可判率，
按判定池×可判性排序。口径同检249 Adonis extract_traits（简化）。"""
import json
import os
import re
import warnings

import fitz

warnings.filterwarnings('ignore', module='rdata')
import rdata  # noqa: E402
import sys  # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
PDF_DIR = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/'
SL = os.path.join(_HERE, 'stomata_loop')
sys.path.insert(0, SL)
from phase_a_phenotype import Phylo  # noqa: E402

_pd = rdata.read_rda(os.path.join(SL, 'data', 'gbotb_extended_tpl.rda'))
_phylo = Phylo.from_rda(list(_pd.values())[0])
tips_by_genus = {}
for t in _phylo.labels.values():
    g = t.split('_')[0].lower()
    tips_by_genus.setdefault(g, []).append(t)

# 属级果型默认表（科共衍征→属默认，检8/10/24/42/55/57/65/71 先例）
GENUS_DEFAULT_FRUIT = {
    'allium': 'capsule', 'erysimum': 'capsule', 'arabis': 'capsule',
    'lepidium': 'capsule', 'alyssum': 'capsule', 'dontostemon': 'capsule',
    'chorispora': 'capsule', 'teucrium': 'nutlet', 'clinopodium': 'nutlet',
    'thymus': 'nutlet', 'stachys': 'nutlet', 'mentha': 'nutlet',
    'androsace': 'capsule', 'arenaria': 'capsule', 'cerastium': 'capsule',
    'minuartia': 'capsule', 'youngia': 'achene', 'orobanche': 'capsule',
    'callicarpa': 'drupe', 'ligustrum': 'drupe', 'seseli': 'cremocarp',
    'tylophora': 'follicle', 'marsdenia': 'follicle',
    'ceropegia': 'follicle', 'hedychium': 'capsule', 'curcuma': 'capsule',
    'linaria': 'capsule', 'lagotis': 'capsule', 'gentianella': 'capsule',
    'ophiopogon': 'berry', 'maianthemum': 'berry', 'paris': 'capsule',
    'disporum': 'berry', 'hemerocallis': 'capsule', 'gagea': 'capsule',
    'ribes': 'berry', 'heliotropium': 'drupe', 'ehretia': 'drupe',
    'lycoris': 'capsule', 'hylotelephium': 'follicle', 'itea': 'capsule',
    'lycianthes': 'berry', 'jasminum': 'berry', 'picea': 'cone',
    'delphinium': 'follicle',
}

FRUIT_KW = re.compile(
    r'(?i)\b(achenes?|berries?|baccate|capsules?|drupes?|follicles?|'
    r'nuts?|nutlets?|pomes?|samaras?|syconia|utricles?|mericarps?|'
    r'pepos?|caryopses?|syncarps?|cones?|seeds?)')
SHAPE_WORDS = ['reniform', 'cordate', 'oval', 'linear', 'lanceolate', 'ovate',
               'elliptic', 'oblong', 'obovate', 'filiform', 'setaceous',
               'orbicular', 'rhombic', 'pinnatifid', 'pinnatisect',
               'pinnatipartite']


def parse_blocks(pdf, genus):
    doc = fitz.open(pdf)
    text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
    doc.close()
    text = re.sub(r'-\n', '', text)
    pat = re.compile(
        rf'(?m)^\d{{1,3}}\.\s+{genus.capitalize()}\s+([a-z][a-z-]+)')
    titles = [(m.start(), m.group(1))
              for m in pat.finditer(text)]
    blocks = {}
    for (pos, epi), (nxt, _) in zip(titles, titles[1:] + [(len(text), '')]):
        block = text[pos:nxt]
        if epi in ('sect', 'ser', 'subg', 'f', 'var'):
            continue
        if re.search(r'is (the basionym of|a synonym of)', block[:400]):
            continue
        blocks.setdefault(epi, block)
    return blocks


def extract_traits(block, default_fruit):
    t = {}
    m = FRUIT_KW.search(block[:600])
    if m:
        t['fruit'] = m.group(1).lower()
    elif default_fruit:
        t['fruit'] = default_fruit + '(默认)'
    head = block[:600]
    if re.search(r'(?i)\btrees?\b', head):
        t['habit'] = 'tree'
    elif re.search(r'(?i)\bshrubs?\b', head):
        t['habit'] = 'shrub'
    elif re.search(r'(?i)\bsubshrubs?\b', head):
        t['habit'] = 'subshrub'
    elif re.search(r'(?i)\bherbs?\b', head):
        t['habit'] = 'herb'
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
    m = re.search(r'(?i)(?:leaf\s+)?blades?[^.;]{0,160}?'
                  r'\d+(?:\.\d+)?\s*[–—-]\s*\d+(?:\.\d+)?\s*[×x]\s*'
                  r'(?:\(\d+(?:\.\d+)?[–—-]\))?'
                  r'\d+(?:\.\d+)?\s*[–—-]\s*(\d+(?:\.\d+)?)\s*cm', block)
    if m:
        t['leaf_cm'] = float(m.group(1))
    for p in (r'(?i)leaflets?\s+blades?\s+([^.;]{0,220})',
              r'(?i)(?:leaf\s+)?blades?\s+([^.;]{0,220})',
              r'(?i)leaves\s+([^.;]{0,220})'):
        m = re.search(p, block)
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
    rows = json.load(open(os.path.join(_HERE, '_scan250.json')))
    cand = [r for r in rows if r['genus'] in GENUS_DEFAULT_FRUIT
            or r['fruit'] >= 3][:22]
    out = []
    for r in cand:
        g, pdf_fn = r['genus'], r['pdf']
        default = GENUS_DEFAULT_FRUIT.get(g)
        blocks = parse_blocks(os.path.join(PDF_DIR, pdf_fn), g)
        tips = set(tips_by_genus.get(g, []))
        recs = []
        for epi, blk in blocks.items():
            t = extract_traits(blk, default)
            t['epithet'] = epi
            tip = f'{g}_{epi}'
            t['on_tree'] = tip in tips
            recs.append(t)
        pool = [x for x in recs if x.get('fruit') and x['on_tree']]
        n = len(pool)
        if n == 0:
            continue
        cov = {k: sum(1 for x in pool if x.get(k)) / n
               for k in ('habit', 'height_m', 'leaf_cm', 'leaf_shape')}
        n_hab = len({x['habit'] for x in pool if x.get('habit')})
        n_shp = len({x['leaf_shape'] for x in pool if x.get('leaf_shape')})
        explicit_rate = round(r['fruit'] / r['blocks'], 2)
        score = n * (cov['habit'] + cov['height_m'] + cov['leaf_cm']
                     + cov['leaf_shape'])
        out.append(dict(genus=g, pdf=pdf_fn, blocks=r['blocks'],
                        explicit_rate=explicit_rate,
                        default=default, pool=n, pool_cov=cov,
                        habit_states=n_hab, shape_states=n_shp,
                        score=round(score, 2)))
    out.sort(key=lambda x: -x['score'])
    print(f'{"genus":<15}{"pool":>5}{"hab":>6}{"hgt":>6}{"lf":>6}{"shp":>6}'
          f'{"h_st":>5}{"s_st":>5}{"expl":>6}{"score":>7}  fruit-path')
    for x in out:
        c = x['pool_cov']
        print(f'{x["genus"]:<15}{x["pool"]:>5}'
              f'{c["habit"]:>6.2f}{c["height_m"]:>6.2f}{c["leaf_cm"]:>6.2f}'
              f'{c["leaf_shape"]:>6.2f}{x["habit_states"]:>5}'
              f'{x["shape_states"]:>5}{x["explicit_rate"]:>6}'
              f'{x["score"]:>7}  {x["default"] or "显式"}')
    json.dump(out, open(os.path.join(_HERE, '_scan250b.json'), 'w'),
              ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
