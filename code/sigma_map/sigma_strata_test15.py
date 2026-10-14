#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test15.py — 族1检15：策展纵深（MADS B/C 类+TCP 残差+Oryza 串联对定位）。

① MADS B/C 类（PI/AG）tandem_frac 对照检13 均值——梯度确证为 A 类特例。
② TCP15/TCP3 串联物种的谱系（科）聚集注释。
③ IAA28 的 Os01 串联对座位坐标定位（Ensembl lookup）→ 距离→年代定性。

输出: sigma_strata_test15_output.json
"""
import json
import os
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')
sys.path.insert(0, SL)

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test15_predictions.json')
MEAN13 = 0.151

# 物种→科（面板 111 种的主要谱系规则，nominal 口径）
import re as _re

FAMILY_RULES = [
    (_re.compile(r'^(olea|fraxinus|jasminum)'), 'Oleaceae'),
    (_re.compile('^(arabidopsis|brassica|camelina|eutrema|capsella|thellungiella)'), 'Brassicaceae'),
    (_re.compile('^(prunus|malus|pyrus|rosa|fragaria|rubus|cotoneaster|sorbus)'), 'Rosaceae'),
    (_re.compile(r'^(glycine|phaseolus|vigna|pisum|medicago|trifolium|cajanus|lupinus'
                 r'|vicia|lathyrus|cicer|arachis|lotus)'), 'Fabaceae'),
    (_re.compile('^(solanum|nicotiana|capsicum|petunia)'), 'Solanaceae'),
    (_re.compile(r'^(oryza|zea|sorghum|setaria|triticum|hordeum|secale|aegilops'
                 r'|brachypodium|lolium|panicum|digitaria|eragrostis|leersia'
                 r'|echinochloa|avena|saccharum)'), 'Poaceae'),
    (_re.compile('^(cucumis|citrullus|cucurbita|cucurbita)'), 'Cucurbitaceae'),
    (_re.compile('^(gossypium|theobroma|populus|salix|manihot|ricinus|jatropha)'), 'Malpighiales-Malvales'),
    (_re.compile('^(vitis)'), 'Vitaceae'),
    (_re.compile('^(quercus|castanea|fagus|betula)'), 'Fagales'),
    (_re.compile('^(juglans|carya)'), 'Juglandaceae'),
    (_re.compile('^(actinidia)'), 'Actinidiaceae'),
    (_re.compile('^(daucus)'), 'Apiaceae'),
    (_re.compile('^(helianthus|lactuca|cynara|carthamus|chrysanthemum)'), 'Asteraceae'),
    (_re.compile('^(ipomoea)'), 'Convolvulaceae'),
    (_re.compile('^(aquilegia|nelumbo|papaver)'), 'basal-eudicot'),
    (_re.compile('^(amborella)'), 'Amborellales'),
    (_re.compile('^(physcomitrium|selaginella|spirodela|azolla)'), 'non-eudicot'),
]


def family_of(sp):
    for pat, fam in FAMILY_RULES:
        if pat.match(sp):
            return fam
    return 'other'


def load_homology(at_id):
    p = os.path.join(_CACHE, f'homology_{at_id}.json')
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding='utf-8'))['data'][0]['homologies']


def copies_of(hs):
    c = Counter()
    for h in hs:
        sp = h['target'].get('species', '').lower()
        c[sp] += 1
    return c


def four_bucket(copies):
    poly = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) <= 35 and c >= 2}
    tandem = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) > 70 and c >= 2}
    return poly, tandem


def lookup_coords(ids):
    """Ensembl lookup 批量取坐标。"""
    out = {}
    for gid in ids:
        url = (f'https://rest.ensembl.org/lookup/id/{gid}'
               '?content-type=application/json;expand=0')
        try:
            p = subprocess.run(['curl', '-s', '-m', '30', url],
                               capture_output=True, text=True, timeout=60)
            d = json.loads(p.stdout)
            out[gid] = dict(seq_region=d.get('seq_region_name'),
                            start=d.get('start'), end=d.get('end'))
        except Exception as e:
            out[gid] = dict(error=str(e))
    return out


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))

    # ① MADS B/C 类
    print('[1/3] MADS B/C 类（PI/AG）tandem_frac…')
    mads_bc = {}
    for at_id, name in [('AT5G20240', 'PI'), ('AT4G18960', 'AG')]:
        hs = load_homology(at_id)
        if not hs:
            mads_bc[name] = dict(note='缓存缺失')
            continue
        copies = copies_of(hs)
        poly, tandem = four_bucket(copies)
        n = len(copies)
        mads_bc[name] = dict(
            n_species=n, tandem_frac=round(len(tandem) / n, 3),
            tandem_top=dict(sorted(tandem.items(), key=lambda x: -x[1])[:3]))
    j1 = all(v.get('tandem_frac', 1) < MEAN13 for v in mads_bc.values())
    for k, v in mads_bc.items():
        print(f"  {k}: tandem_frac={v.get('tandem_frac')}")

    # ② TCP 残差谱系
    print('[2/3] TCP15/TCP3 串联物种谱系聚集…')
    tcp_res = {}
    j2_cnt = 0
    for at_id, name in [('AT1G69690', 'TCP15'), ('AT1G53230', 'TCP3')]:
        hs = load_homology(at_id)
        if not hs:
            continue
        copies = copies_of(hs)
        _, tandem = four_bucket(copies)
        fams = Counter(family_of(s) for s in tandem)
        n_fam = len(fams)
        if n_fam <= 5:
            j2_cnt += 1
        tcp_res[name] = dict(n_tandem=len(tandem), n_families=n_fam,
                             families=dict(fams.most_common()))
        print(f"  {name}: {len(tandem)} 种 / {n_fam} 科 {dict(fams.most_common(4))}")
    j2 = j2_cnt == 2

    # ③ Oryza Os01 串联对定位
    print('[3/3] Os01 串联对坐标定位…')
    ids = ['Os01g0190300', 'Os01g0741900', 'Os05g0523300', 'Os02g0228900']
    coords = lookup_coords(ids)
    pair = coords.get('Os01g0190300', {})
    pair2 = coords.get('Os01g0741900', {})
    dist = None
    if pair.get('start') and pair2.get('start') and \
            pair.get('seq_region') == pair2.get('seq_region'):
        dist = abs(pair['start'] - pair2['start'])
    j3 = dist is not None and dist < 15_000_000
    print(f"  Os01 对距离: {dist} bp ({'近距串联' if j3 else '分段重复'})")

    judged = {
        'mads_bc_clean': dict(prediction='2/2 PI/AG < 0.151',
                              observed={k: v.get('tandem_frac')
                                        for k, v in mads_bc.items()},
                              hit=bool(j1)),
        'tcp_residual_lineage': dict(prediction='两基因串联物种科数≤5',
                                     observed={k: v['n_families']
                                               for k, v in tcp_res.items()},
                                     hit=bool(j2)),
        'os01_pair_proximal': dict(prediction='Os01 对距离<15Mb（近距串联）',
                                   observed=(f'{dist} bp' if dist
                                             else '坐标不可得'),
                                   hit=bool(j3)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-curated-deep' if n_hit >= 2 else f'PARTIAL {n_hit}/3'

    out = dict(date='2026-10-12',
               test='族1检15 策展纵深（MADS B/C+TCP 残差+Oryza 串联对定位）',
               mads_bc=mads_bc, tcp_residual=tcp_res,
               oryza_coords=coords, os01_pair_dist_bp=dist,
               judged=judged, n_hit=n_hit, verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_strata_test15_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/3）')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
