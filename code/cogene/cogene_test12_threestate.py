#!/usr/bin/env python3
"""cogene_test12 三态重判：Piya 策展目录（12 互作 vs 4 金标准阴性）完全分离检验
基线：test7b PARTIAL-SEPARATION（ETT 阴性对与互作组下段重叠=祖先残留）"""
import json, os, sys
import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
CATALOG = os.path.join(HERE, 'output', 'aux_iaa_arf_curated_catalog.json')
T7 = os.path.join(HERE, 'output', 'cogene_test7_pilot.json')
T7B = os.path.join(HERE, 'output', 'cogene_test7b_reclassify.json')
OUT = os.path.join(HERE, 'output', 'cogene_test12_threestate.json')

cat = json.load(open(CATALOG))
t7 = json.load(open(T7))

# test7 已算的 21 组合 K-APC 值（r60 Compara，重分类零重算）
apc_of = {}
for r in t7['results']:
    if 'obs_top50_apc' in r:
        apc_of[frozenset((r['g1'], r['g2']))] = r['obs_top50_apc']

AT = {'IAA1':'AT4G14560','IAA28':'AT5G25890','SHY2':'AT1G04240','AXR3':'AT1G04250',
      'ARF6':'AT5G20240','ARF8':'AT5G37020','ETT':'AT2G33860'}
AT['ARF6'] = 'AT1G30330'  # ARF6=AT1G30330（覆盖错笔警：PI=AT5G20240）
AT2SYM = {v: k for k, v in AT.items()}

def P(a, b): return frozenset((AT[a], AT[b]))

results = []
inter_vals, gold_neg_vals = [], []
for pair in cat['curated_interactions']:
    a, b = pair
    v = apc_of.get(P(a, b))
    results.append({'sym': f'{a}×{b}', 'state': 'curated_interaction',
                    'obs_kapc': v, 'in_test7': v is not None})
    if v is not None: inter_vals.append(v)
for pair in cat['tested_negative']:
    a, b = pair
    v = apc_of.get(P(a, b))
    results.append({'sym': f'{a}×{b}', 'state': 'tested_negative_gold',
                    'obs_kapc': v, 'in_test7': v is not None})
    if v is not None: gold_neg_vals.append(v)

print('=== 互作组（12 策展互作）===')
for r in results:
    if r['state'] == 'curated_interaction':
        print(f"  {r['sym']}: {r['obs_kapc']}")
print('=== 金标准阴性（4 ETT/ARF3 缺 CTD）===')
for r in results:
    if r['state'] == 'tested_negative_gold':
        print(f"  {r['sym']}: {r['obs_kapc']}")

# 完全分离检验（对照 test7b PARTIAL）
inter_sorted = sorted(inter_vals)
neg_sorted = sorted(gold_neg_vals)
full_sep = all(g < min(inter_vals) for g in neg_sorted)
overlap_count = sum(1 for g in gold_neg_vals if g >= min(inter_vals)) if inter_vals else 0

# MWU：阴性 > 互作（祖先残留方向）
u, p_res = sps.mannwhitneyu(gold_neg_vals, inter_vals, alternative='greater')
print('阴性>互作 MWU p:', round(float(p_res), 4))

# 判定
if full_sep:
    verdict = 'FULL-SEPARATION (祖先残留假阳性——test7b PARTIAL 修正为可分)'
elif p_res < 0.05:
    verdict = 'ANCESTRAL-RESIDUE-CONFIRMED (阴性显著高于互作——祖先残留强确证)'
else:
    verdict = 'PARTIAL-SEPARATION-CONFIRMED (重叠但无显著差异——祖先残留边界维持)'

print('\n判定:', verdict)
print('对照基线: test7b PARTIAL-SEPARATION')

json.dump({'meta': {'design': 'Piya 2015 正文级策展三态重判——12 策展互作 vs 4 金标准阴性（ETT 缺 CTD 测过+结构不可能双重支持）',
                    'apc_source': 'test7 r60 Compara K-APC（零重算复用）',
                    'baseline': 'test7b PARTIAL-SEPARATION'},
           'results': results,
           'stats': {'inter_vals': sorted(inter_vals), 'gold_neg_vals': sorted(gold_neg_vals),
                     'full_separation': full_sep,
                     'mwu_neg_greater_p': round(float(p_res), 4)},
           'verdict': verdict,
           'verdict_note': ('三态策展目录下金标准阴性（ETT 缺 CTD×4 Aux/IAA）与策展互作组的'
                           'K 区 APC 分布对比——祖先互作残留假说的决定性检验：'
                           '若阴性对 APC 仍与互作组重叠，则序列共变信号确实携带祖先残留'
                           '（非当前互作特异），判据适用域边界最终确立。'),
           'curated_catalog': CATALOG},
          open(OUT, 'w'), ensure_ascii=False, indent=1)
print('产物:', OUT)
