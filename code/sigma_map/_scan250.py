#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""_scan250.py — 族2检250 候选批量上树预检排序。
对未测属逐一估算：种级块数/果型显式率/精确上树数（tips 前缀==属名计数）。
复用 _scan160 结构；已测属清单自动从脚本文件名提取（249 检后快照）。"""
import json
import os
import re
import fitz

_HERE = os.path.dirname(os.path.abspath(__file__))
PDF_DIR = '/Users/jiaogenlin/Projects/ai-half/data/FOC_pdfs/'

# 已测属（自动提取：sigma_family2_<genus>.py；排除非属名工具文件）
TESTED = set()
for fn in os.listdir(_HERE):
    m = re.match(r'sigma_family2_([a-z_]+)\.py$', fn)
    if m and m.group(1) not in (
            'blind', 'panorama', 'lambda_panorama', 'sensitivity',
            'threshold', 'test110', 'test113'):
        TESTED.add(m.group(1))
TESTED |= {'rhododendron', 'ilex', 'pyrus', 'rubus', 'salix', 'sorbus',
           'gnetum'}  # blind 系列别名

# GBOTB tips（rda 树文件，同检管线加载方式）
import warnings
warnings.filterwarnings('ignore', module='rdata')
import rdata
import sys
sys.path.insert(0, os.path.join(_HERE, 'stomata_loop'))
from phase_a_phenotype import Phylo  # noqa: E402
_SL = os.path.join(_HERE, 'stomata_loop')
_pd = rdata.read_rda(os.path.join(_SL, 'data', 'gbotb_extended_tpl.rda'))
_phylo = Phylo.from_rda(list(_pd.values())[0])
tips_all = list(_phylo.labels.values())
tips_by_genus = {}
for t in tips_all:
    g = t.split('_')[0].lower()
    tips_by_genus[g] = tips_by_genus.get(g, 0) + 1

FRUIT_KW = re.compile(
    r'(?i)\b(achenes?|berries?|baccate|capsules?|drupes?|follicles?|'
    r'nuts?|nutlets?|pomes?|samaras?|syconia|utricles?|mericarps?|'
    r'pepos?|caryopses?|syncarps?|cones?|seeds?)')


def scan_pdf(path):
    try:
        doc = fitz.open(path)
        text = '\n'.join(doc[i].get_text('text') for i in range(len(doc)))
        doc.close()
    except Exception:
        return []
    text = re.sub(r'-\n', '', text)
    marks = [(m.start(), m.group(1))
             for m in re.finditer(r'(?m)^\d{1,3}\.\s+([A-Z][a-z]+)(?=\s+[a-z])',
                                  text)]
    if not marks:
        return []
    out = {}
    for i, (pos, genus) in enumerate(marks):
        end = marks[i + 1][0] if i + 1 < len(text) and i + 1 < len(marks) \
            else len(text)
        blk = text[pos:end]
        if len(blk) < 80 or len(blk) > 4000:
            continue
        if not re.match(r'^\d{1,3}\.\s+[A-Z][a-z]+\s+[a-z]', blk):
            continue
        if re.search(r'[\u4e00-\u9fff]', blk[:200]):
            continue
        g = genus.lower()
        d = out.setdefault(g, dict(blocks=0, fruit=0, fruit_words={}))
        d['blocks'] += 1
        m = FRUIT_KW.search(blk[:600])
        if m:
            d['fruit'] += 1
            w = m.group(1).lower()
            d['fruit_words'][w] = d['fruit_words'].get(w, 0) + 1
    return [(g, d) for g, d in out.items()]


def main():
    rows = []
    for fn in sorted(os.listdir(PDF_DIR)):
        if not fn.endswith('.pdf'):
            continue
        for g, d in scan_pdf(os.path.join(PDF_DIR, fn)):
            if g in TESTED:
                continue
            if d['blocks'] < 8:
                continue
            rows.append(dict(
                genus=g, pdf=fn, blocks=d['blocks'],
                fruit=d['fruit'],
                fruit_rate=round(d['fruit'] / d['blocks'], 2),
                fruit_words=d['fruit_words'],
                on_tree=tips_by_genus.get(g, 0)))
    rows.sort(key=lambda r: (-r['on_tree'], -r['fruit_rate'], -r['blocks']))
    print(f'{"genus":<16}{"blocks":>7}{"fruit":>7}{"rate":>6}{"tree":>6}'
          f'  top-fruit  pdf')
    for r in rows[:45]:
        fw = sorted(r['fruit_words'].items(), key=lambda x: -x[1])[:2]
        fws = ','.join(f'{k}:{v}' for k, v in fw)
        print(f'{r["genus"]:<16}{r["blocks"]:>7}{r["fruit"]:>7}'
              f'{r["fruit_rate"]:>6}{r["on_tree"]:>6}  {fws:<14} {r["pdf"]}')
    json.dump(rows, open(os.path.join(_HERE, '_scan250.json'), 'w'),
              ensure_ascii=False, indent=1)
    print(f'\n共 {len(rows)} 未测属候选（blocks>=8）→ _scan250.json')


if __name__ == '__main__':
    main()
