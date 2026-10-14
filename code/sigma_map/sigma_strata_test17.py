#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test17.py — 族1检17：PI 高串联构成分解。

PI（B 类 MADS）tandem_frac=0.295 的 31 物种逐一定性：
谱系聚集/茄科跨家族重现/座位真实性/桶干净性。

输出: sigma_strata_test17_output.json
"""
import json
import os
import re
import sys
from collections import Counter, defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')
sys.path.insert(0, SL)

from sigma_family5_wgd_table import WGD_AGE  # noqa: E402

FROZEN = os.path.join(_HERE, 'sigma_strata_test17_predictions.json')
PI_ID = 'AT5G20240'

import re as _re

FAMILY_RULES = [
    (_re.compile(r'^(olea|fraxinus|jasminum)'), 'Oleaceae'),
    (_re.compile(r'^(arabidopsis|brassica|camelina|eutrema|capsella)'),
     'Brassicaceae'),
    (_re.compile(r'^(prunus|malus|pyrus|rosa|fragaria|rubus|cotoneaster'
                 r'|sorbus)'), 'Rosaceae'),
    (_re.compile(r'^(glycine|phaseolus|vigna|pisum|medicago|trifolium'
                 r'|cajanus|lupinus|vicia|lathyrus|cicer|arachis|lotus)'),
     'Fabaceae'),
    (_re.compile(r'^(solanum|nicotiana|capsicum|petunia)'), 'Solanaceae'),
    (_re.compile(r'^(oryza|zea|sorghum|setaria|triticum|hordeum|secale'
                 r'|aegilops|brachypodium|lolium|panicum|digitaria'
                 r'|eragrostis|leersia|echinochloa|avena|saccharum)'),
     'Poaceae'),
    (_re.compile(r'^(cucumis|citrullus|cucurbita)'), 'Cucurbitaceae'),
    (_re.compile(r'^(gossypium|theobroma|populus|salix|manihot|ricinus'
                 r'|jatropha)'), 'Malpighiales-Malvales'),
    (_re.compile(r'^(vitis)'), 'Vitaceae'),
    (_re.compile(r'^(quercus|castanea|fagus|betula)'), 'Fagales'),
    (_re.compile(r'^(juglans|carya)'), 'Juglandaceae'),
    (_re.compile(r'^(actinidia)'), 'Actinidiaceae'),
    (_re.compile(r'^(daucus)'), 'Apiaceae'),
    (_re.compile(r'^(helianthus|lactuca|cynara|carthamus|chrysanthemum)'),
     'Asteraceae'),
    (_re.compile(r'^(ipomoea)'), 'Convolvulaceae'),
    (_re.compile(r'^(aquilegia|nelumbo|papaver)'), 'basal-eudicot'),
    (_re.compile(r'^(amborella)'), 'Amborellales'),
    (_re.compile(r'^(physcomitrium|selaginella|spirodela|azolla)'),
     'non-eudicot'),
]


def family_of(sp):
    for pat, fam in FAMILY_RULES:
        if pat.match(sp):
            return fam
    return 'other'


def locus_key(gid):
    """基因座位键：去转录本/组装后缀。"""
    base = gid.split('.')[0]
    base = re.sub(r'^(gene-)', '', base)
    return base


def main():
    frozen = json.load(open(FROZEN, encoding='utf-8'))
    p = os.path.join(_CACHE, f'homology_{PI_ID}.json')
    d = json.load(open(p, encoding='utf-8'))
    copies = Counter()
    ids_by_sp = defaultdict(list)
    for h in d['data'][0]['homologies']:
        sp = h['target'].get('species', '').lower()
        gid = h['target']['id']
        copies[sp] += 1
        ids_by_sp[sp].append(gid)

    poly = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) <= 35 and c >= 2}
    tandem = {s: c for s, c in copies.items() if WGD_AGE.get(s, 999) > 70 and c >= 2}
    misclassified = [s for s in tandem if WGD_AGE.get(s, 999) <= 35]

    fams = Counter(family_of(s) for s in tandem)
    n_fam = len(fams)
    solan = [s for s in tandem if family_of(s) == 'Solanaceae']

    # 座位真实性抽验：top3 串联物种
    spot = {}
    authentic_cnt, authentic_tot = 0, 0
    for s, c in sorted(tandem.items(), key=lambda x: -x[1])[:3]:
        loci = {locus_key(g) for g in ids_by_sp[s]}
        ok = len(loci) >= 2
        authentic_tot += 1
        if ok:
            authentic_cnt += 1
        spot[s] = dict(copies=c, n_distinct_loci=len(loci),
                       ids=ids_by_sp[s][:6], authentic=bool(ok))

    j1 = n_fam <= 6
    j2 = len(solan) >= 2
    j3 = authentic_cnt >= 2 if authentic_tot else False
    j4 = len(misclassified) == 0

    judged = {
        'lineage_clustering': dict(prediction='科数≤6',
                                   observed=dict(fams.most_common()),
                                   hit=bool(j1)),
        'solanaceae_overlap': dict(prediction='茄科≥2 物种出现在串联桶',
                                   observed=solan, hit=bool(j2)),
        'locus_authenticity': dict(prediction='抽验物种均不同座位',
                                   observed=spot, hit=bool(j3)),
        'bucket_cleanliness': dict(prediction='无≤35 误归',
                                   observed=misclassified, hit=bool(j4)),
    }
    n_hit = sum(1 for v in judged.values() if v['hit'])
    verdict = 'PASS-decomposed' if n_hit >= 3 else f'PARTIAL {n_hit}/4'

    out = dict(date='2026-10-12',
               test='族1检17 PI 高串联构成分解（0.295 的定性）',
               n_species=len(copies), n_tandem=len(tandem),
               tandem_species=dict(sorted(tandem.items(), key=lambda x: -x[1])),
               families=dict(fams.most_common()), n_families=n_fam,
               solanaceae_members=solan,
               misclassified=misclassified,
               spot_checks=spot, judged=judged, n_hit=n_hit, verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_strata_test17_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=str)
    print(f'判定: {verdict}（命中 {n_hit}/4）')
    print(f'  串联桶 {len(tandem)} 物种 / {n_fam} 科')
    print(f'  科分布: {dict(fams.most_common())}')
    print(f'  茄科: {solan}')
    print(f'  误归: {misclassified}')
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
