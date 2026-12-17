#!/usr/bin/env python3
"""lexA 表观半衰期（补19）与已发表 LexA–DNA 解离动力学数值的文献对照.

文献值来自 PubMed (eutils) 检索摘要 + Europe PMC 全文 XML（2026-12-17 取）。
只录论文明确写出的数值/原话；无明确数值的条目只记定性原话（N/A）。
输出: j1_lexa_lit_kinetics_result.json
"""
import json
import math
import os

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'j1_lexa_lit_kinetics_result.json')
TERMS = ['LexA DNA dissociation', 'LexA operator binding kinetics', 'LexA repressor dissociation constant',
         'LexA operator affinity', 'LexA DNA binding half-life', 'LexA turnover DNA binding']

OUR = {'t_half_min': 37.6, 'ci95_min': [28.4, 48.2], 'k_per_min': 0.0181}


def main():
    our_s = OUR['t_half_min'] * 60.0
    our_k = math.log(2) / our_s

    entries = [
        {
            'id': 'Culyba2018', 'organism': 'E. coli LexA', 'method': 'fluorescence anisotropy stopped-flow (in vitro)',
            'citation': 'Culyba MJ, Kubiak JM, Mo CY, Goulian M, Kohli RM. PLoS Genet. 2018;14(6):e1007405.',
            'pmid': '29856734', 'doi': '10.1371/journal.pgen.1007405', 'pmcid': 'PMC5999292',
            'quantity': 'LexA-operator dissociation half-life t1/2 (=ln2/koff)',
            'values_text': 'synthetic operator series (16 probes): 1.9 s <= t1/2 <= 492 s; native 28 E. coli operators: t1/2 span ~2.5 logs; Kd 8-170 nM (EMSA)',
            'quote': 'We found the dissociation rates spanned a wide range (1.9 s <= t1/2 <= 492 s) for this series of synthetic operator probes (Fig 5). ... We found t1/2 values spanned a wide range of ~2.5 logs (Fig 3C).',
            'derived': {'t_half_s_min': 1.9, 't_half_s_max': 492.0,
                        'k_s_min': round(math.log(2) / 492.0, 6), 'k_s_max': round(math.log(2) / 1.9, 4)},
            'note': 'synthetic series designed to span the native E. coli operator strength range',
        },
        {
            'id': 'Kuehner2004', 'organism': 'E. coli LexA', 'method': 'AFM single-molecule force spectroscopy',
            'citation': 'Kuhner F, Costa LT, Bisch PM, Thalhammer S, Heckl WM, Gaub HE. Biophys J. 2004;87(4):2683-90.',
            'pmid': '15454462', 'doi': '10.1529/biophysj.104.048868', 'pmcid': 'PMC1304687',
            'quantity': 'dissociation rates (force-driven unbinding, AFM)',
            'values_text': 'koff = 0.045 s^-1 (recA operator), 0.13 s^-1 (yebG operator) -> t1/2 = 15.4 s and 5.3 s',
            'quote': 'We measured the dissociation rates to be 0.045 s(-1) for recA and 0.13 s(-1) for yebG, respectively',
            'derived': {'t_half_s_recA': round(math.log(2) / 0.045, 1), 't_half_s_yebG': round(math.log(2) / 0.13, 1)},
            'note': 'force-assisted unbinding; not spontaneous solution koff',
        },
        {
            'id': 'Chatterjee2021', 'organism': 'M. tuberculosis LexA (not E. coli)', 'method': 'bio-layer interferometry (BLI, in vitro)',
            'citation': 'Chatterjee C, Majumdar S, Deshpande S, Pant D, Matheshwaran S. Biosci Rep. 2021;41(11):BSR20211419.',
            'pmid': '34792534', 'doi': '10.1042/BSR20211419', 'pmcid': 'PMC8607333',
            'quantity': 'koff (4 SOS boxes), Kd',
            'values_text': 'koff = 0.53-2.28 x 10^-3 s^-1 (rv3074 0.53; recA 0.59; lexA 1.01; dnaE2 2.28) -> t1/2 = 5.1-21.8 min; Kd = 0.98-3.86 nM',
            'quote': 'Table 3: rv3074 koff 0.53 +- 0.004 (x10^-3 s^-1); recA 0.59 +- 0.004; lexA 1.01 +- 0.004; dnaE2 2.28 +- 0.007; KD 0.98-3.86 nM',
            'derived': {'t_half_min_min': round(math.log(2) / 2.28e-3 / 60, 1), 't_half_min_max': round(math.log(2) / 0.53e-3 / 60, 1)},
            'note': 'Mycobacterium tuberculosis LexA, not E. coli ortholog',
        },
        {
            'id': 'Butala2011', 'organism': 'E. coli LexA', 'method': 'SPR (in vitro)',
            'citation': 'Butala M et al. Nucleic Acids Res. 2011;39(15):6546-57.',
            'pmid': '21576225', 'doi': '10.1093/nar/gkr265', 'pmcid': 'PMC3159453',
            'quantity': 'dissociation rates (qualitative only in text; numeric values in figures)',
            'values_text': 'N/A (rates not given numerically in the text)',
            'quote': 'while LexA exhibits diverse dissociation rates from operators, it interacts extremely rapidly with DNA target sites',
            'derived': None,
            'note': 'recA and tisB similar; cka slower; no numbers extracted',
        },
    ]
    for e in entries:
        e['our_t_half_over_max_measured'] = None
    # ratio comparisons
    c = entries[0]
    c['comparison'] = 'our apparent t1/2 (2256 s) is %.2fx the slowest synthetic operator (492 s)' % (our_s / 492.0)
    c['our_k_over_slowest_k'] = round(our_k / (math.log(2) / 492.0), 3)
    k = entries[1]
    k['comparison'] = 'our apparent k %.2e s^-1 is >>100x smaller than AFM force-unbinding rates' % our_k
    ch = entries[2]
    ch['comparison'] = 'our apparent t1/2 (37.6 min) / Mtb slowest t1/2 (%.1f min) = %.2fx' % (
        ch['derived']['t_half_min_max'], OUR['t_half_min'] / ch['derived']['t_half_min_max'])

    res = {
        'title': 'lexA 表观半衰期（补19, 37.6 min）与已发表 LexA-DNA 解离动力学数值的文献对照',
        'date': '2026-12-17',
        'our_value': {'t_half_min': OUR['t_half_min'], 'ci95_min': OUR['ci95_min'],
                      't_half_s': round(our_s, 1), 'k_app_per_s': round(our_k, 7),
                      'source': 'j1_lexa_decay_result.json (20 15min peaks median; single-index fit)'},
        'literature_search': {'database': 'PubMed eutils (esearch/efetch) + Europe PMC fullTextXML',
                              'queries': TERMS,
                              'note': 'numeric values only from quoted text/tables; no numeric in text -> N/A'},
        'entries': entries,
        'summary_reading': [
            'E. coli in vitro LexA-operator t1/2 measured by stopped-flow: 1.9-492 s (Culyba 2018 synthetic series spanning native range; native range ~2.5 logs).',
            'Mtb LexA (BLI) koff 0.53-2.28e-3 s^-1 -> t1/2 5.1-21.8 min (Chatterjee 2021).',
            'AFM force spectroscopy gave much faster koff 0.045-0.13 s^-1 (t1/2 5-15 s; Kuehner 2004).',
            'Our apparent t1/2 37.6 min (2256 s) is ~4.6x longer than the slowest E. coli in vitro operator t1/2 (492 s) and ~1.7x longer than the slowest Mtb LexA t1/2 (21.8 min).',
            '=> 与 in vitro 解离时间尺度相比，我们的表观衰减更慢（约 2-5 倍）；这与“表观衰减混入重结合/蛋白水平动态”一致，不能直接读作 koff。',
        ],
    }
    json.dump(res, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1)[:4000])
    print('written:', OUT)


if __name__ == '__main__':
    main()
