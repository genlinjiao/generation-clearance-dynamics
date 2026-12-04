#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test2 试点（冻结 cogene_test2_freeze.json 字面执行）：同家族背景差分。

判据：MADS 互作对 vs 同家族非互作对（SVP/FLC 端）的 obs APC 组间对比。
J1 逐对：互作对 > 对照中位（>=3/4）
J2 组间：单侧 Mann-Whitney U p<0.05
J3 锚点差分：Δ(AP3)、Δ(PI) 同向 >0
无置换（test1 已证无效，判据=组间差分）。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(HERE, 'cogene_test2_freeze.json')
OUT = os.path.join(HERE, 'output', 'cogene_test2_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

def main():
    fr = json.load(open(FREEZE))
    pairs = [(tuple(p['pair']), 'interacting', p['label'])
             for p in fr['design']['interacting']]
    pairs += [(tuple(p['pair']), 'control', p['label'])
              for p in fr['design']['noninteracting_control']]

    seq_cache, results = {}, []
    for (g1, g2), grp, label in pairs:
        for g in (g1, g2):
            if g not in seq_cache:
                seq_cache[g] = t1.read_homology(g)
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < t1.MIN_SP:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'label': label,
                            'skipped': f'n={len(common)}<15'})
            print(f'{g1}×{g2} [{grp}] 跳过 n={len(common)}')
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        M1 = t1.encode({k: a1[k] for k in common}, common)
        M2 = t1.encode({k: a2[k] for k in common}, common)
        APC, _ = t1.cross_mi_apc(M1, M2)
        k = min(t1.TOPK, APC.size)
        obs = float(np.partition(APC.ravel(), -k)[-k:].mean())
        results.append({'g1': g1, 'g2': g2, 'group': grp, 'label': label,
                        'n_species': len(common),
                        'obs_top50_apc': round(obs, 4)})
        print(f'{g1}×{g2} [{grp:12s}] n={len(common):3d} APC={obs:.4f}  {label}',
              flush=True)

    inter = [r['obs_top50_apc'] for r in results
             if r['group'] == 'interacting' and 'obs_top50_apc' in r]
    ctrl = [r['obs_top50_apc'] for r in results
            if r['group'] == 'control' and 'obs_top50_apc' in r]
    ctrl_med = float(np.median(ctrl))
    j1 = sum(1 for v in inter if v > ctrl_med)
    u, p_mw = sps.mannwhitneyu(inter, ctrl, alternative='greater')
    # J3 锚点差分
    def apc_of(a, b):
        for r in results:
            if 'obs_top50_apc' in r and {r['g1'], r['g2']} == {a, b}:
                return r['obs_top50_apc']
        return None
    ap3, pi = 'AT3G54340', 'AT5G20240'
    svp, flc = 'AT2G22540', 'AT5G10140'
    base_ap3 = np.mean([apc_of(ap3, svp), apc_of(ap3, flc)])
    base_pi = np.mean([apc_of(pi, svp), apc_of(pi, flc)])
    d_ap3 = apc_of(ap3, pi) - base_ap3
    d_pi = apc_of(ap3, pi) - base_pi

    j2_pass = p_mw < 0.05
    j3_pass = (d_ap3 > 0) and (d_pi > 0)
    verdict = ('SUPPORT' if (j1 >= 3 and j2_pass) else
               'REFUTED' if (j1 <= 2 and not j2_pass) else 'MIXED/PARTIAL')
    print(f'\nJ1 逐对超中位: {j1}/{len(inter)} (对照中位 {ctrl_med:.4f})')
    print(f'J2 Mann-Whitney 单侧: p={p_mw:.4f}')
    print(f'J3 锚点差分: Δ(AP3)={d_ap3:+.4f} Δ(PI)={d_pi:+.4f} -> {"PASS" if j3_pass else "FAIL"}')
    print('判定:', verdict)

    json.dump({'meta': {'n_inter': len(inter), 'n_ctrl': len(ctrl),
                        'ctrl_median': round(ctrl_med, 4)},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter)}', 'J2_p': round(float(p_mw), 4),
                            'J3_dAP3': round(float(d_ap3), 4),
                            'J3_dPI': round(float(d_pi), 4)},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
