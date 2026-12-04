#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test3 试点（冻结 cogene_test3_freeze.json 字面执行）：文献锚定扩样本差分。

互作组 10 对（文献/screen 支持）vs 对照组 8 对（零互作文献，FLC-SVP 预登记剔除）。
J1 逐对 / J2 Mann-Whitney / J3 锚点差分族。无置换。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(HERE, 'cogene_test3_freeze.json')
OUT = os.path.join(HERE, 'output', 'cogene_test3_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

def main():
    fr = json.load(open(FREEZE))
    pairs = [(tuple(p['pair']), 'interacting', p['label'])
             for p in fr['design']['interacting']]
    pairs += [(tuple(p['pair']), 'control', p['label'])
              for p in fr['design']['control']]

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
                        'n_species': len(common), 'obs_top50_apc': round(obs, 4)})
        print(f'{g1}×{g2} [{grp:11s}] n={len(common):3d} APC={obs:.4f}  {label}',
              flush=True)

    apc_of = {}
    for r in results:
        if 'obs_top50_apc' in r:
            apc_of[frozenset((r['g1'], r['g2']))] = r['obs_top50_apc']

    # J2：对照组剔除 FLC-SVP（预登记），且剔除小样本 n<30 的对照（FLC-AG n=18）做敏感性双口径
    ctrl_all = [r for r in results if r['group'] == 'control' and 'obs_top50_apc' in r]
    ctrl_clean = [r for r in ctrl_all
                  if not {r['g1'], r['g2']} == {'AT5G10140', 'AT2G22540'}
                  and r['n_species'] >= 30]
    inter = [r for r in results if r['group'] == 'interacting' and 'obs_top50_apc' in r]
    inter_v = [r['obs_top50_apc'] for r in inter]
    ctrl_v = [r['obs_top50_apc'] for r in ctrl_clean]
    ctrl_med = float(np.median(ctrl_v))
    j1 = sum(1 for v in inter_v if v > ctrl_med)
    u, p_mw = sps.mannwhitneyu(inter_v, ctrl_v, alternative='greater')

    # J3 锚点差分族
    def anchor(anchor_g, interact_g, ctrl_gs):
        base = [apc_of.get(frozenset((anchor_g, c))) for c in ctrl_gs]
        base = [b for b in base if b is not None]
        a = apc_of.get(frozenset((anchor_g, interact_g)))
        if a is None or not base:
            return None
        return a - float(np.mean(base))

    AP3, PI, AG, SEP3 = 'AT3G54340', 'AT5G20240', 'AT4G18960', 'AT1G24260'
    ds = {
        'AP3': anchor(AP3, PI, ['AT2G22540', 'AT5G10140']),
        'PI': anchor(PI, AP3, ['AT2G22540', 'AT5G10140']),
        'AG': anchor(AG, SEP3, ['AT5G10140', 'AT1G69120']),
        'SEP3': anchor(SEP3, AG, ['AT5G10140']),
    }
    j3_pos = sum(1 for v in ds.values() if v is not None and v > 0)
    j3_total = sum(1 for v in ds.values() if v is not None)

    verdict = ('SUPPORT' if (j1 >= 7 and p_mw < 0.05) else
               'REFUTED' if (j1 <= 4 and p_mw >= 0.05 and j3_pos < 3) else
               'MIXED/PARTIAL')
    print(f'\nJ1 逐对超中位: {j1}/{len(inter_v)} (对照中位 {ctrl_med:.4f}, 对照 n对={len(ctrl_v)})')
    print(f'J2 Mann-Whitney 单侧: p={p_mw:.4f}')
    for kk, v in ds.items():
        print(f'J3 Δ({kk}) = {v:+.4f}' if v is not None else f'J3 Δ({kk}) = N/A')
    print(f'J3 族: {j3_pos}/{j3_total} 正向')
    print('判定:', verdict)

    json.dump({'meta': {'n_inter': len(inter_v), 'n_ctrl_clean': len(ctrl_v),
                        'ctrl_median': round(ctrl_med, 4)},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter_v)}',
                            'J2_p': round(float(p_mw), 4),
                            'J3': {kk: (round(v, 4) if v is not None else None)
                                   for kk, v in ds.items()},
                            'J3_pos': f'{j3_pos}/{j3_total}'},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
