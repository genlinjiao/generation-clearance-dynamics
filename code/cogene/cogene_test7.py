#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""cogene_test7（冻结字面执行）：BioGRID 全目录差分 20 互作 vs 18 零记录对照。

对集合 = output/biogrid_test7_design.json（BioGRID v5.0.262 抓取分类）。
判据 J1/J2/J3 同 test3 结构；对照剔 FLC-SVP + n>=30 守卫。
符号→AT ID 映射内置（全部经端点核实过的缓存基因）。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE = os.path.join(HERE, 'cogene_test7_freeze.json')
DESIGN = os.path.join(HERE, 'output', 'biogrid_test7_design.json')
OUT = os.path.join(HERE, 'output', 'cogene_test7_pilot.json')
os.makedirs(os.path.dirname(OUT), exist_ok=True)

SYM2AT = {
    'AG': 'AT4G18960', 'AP1': 'AT1G69120', 'AP3': 'AT3G54340',
    'PI': 'AT5G20240', 'SEP1': 'AT5G15800', 'SEP3': 'AT1G24260',
    'SEP4': 'AT2G03710', 'SVP': 'AT2G22540', 'FLC': 'AT5G10140',
    'SOC1': 'AT2G45660', 'AGL12': 'AT1G71692',
    'SHY2': 'AT1G04240', 'AXR3': 'AT1G04250', 'IAA1': 'AT4G14560',
    'IAA28': 'AT5G25890', 'ARF6': 'AT1G30330', 'ETT': 'AT2G33860',
    'ARF8': 'AT5G37020',
}

def main():
    dsg = json.load(open(DESIGN))
    pairs = [(tuple(SYM2AT[s] for s in p), 'interacting') for p in dsg['interacting']]
    pairs += [(tuple(SYM2AT[s] for s in p), 'control') for p in dsg['control']]
    sym_of = {v: k for k, v in SYM2AT.items()}

    seq_cache, results = {}, []
    for (g1, g2), grp in pairs:
        for g in (g1, g2):
            if g not in seq_cache:
                seq_cache[g] = t1.read_homology(g)
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < t1.MIN_SP:
            results.append({'g1': g1, 'g2': g2, 'group': grp,
                            'skipped': f'n={len(common)}<15'})
            print(f'{g1}×{g2} 跳过 n={len(common)}')
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        M1 = t1.encode({k: a1[k] for k in common}, common)
        M2 = t1.encode({k: a2[k] for k in common}, common)
        APC, _ = t1.cross_mi_apc(M1, M2)
        k = min(t1.TOPK, APC.size)
        obs = float(np.partition(APC.ravel(), -k)[-k:].mean())
        results.append({'g1': g1, 'g2': g2, 'group': grp,
                        'sym': f'{sym_of[g1]}×{sym_of[g2]}',
                        'n_species': len(common),
                        'obs_top50_apc': round(obs, 4)})
        print(f'{sym_of[g1]:>6s}×{sym_of[g2]:<6s} [{grp:11s}] n={len(common):3d} APC={obs:.4f}',
              flush=True)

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

    def anchor(anchor_g, interact_g, ctrl_gs):
        base = [apc.get(frozenset()) for apc in []]  # placeholder
        return None

    # J3 家族分层读数（如实分层非判据）
    def _fam(r):
        s = {r['g1'], r['g2']}
        IAA = {'AT1G04240','AT1G04250','AT4G14560','AT5G25890'}
        ARF = {'AT1G30330','AT2G33860','AT5G37020'}
        if s <= IAA: return 'IAA-IAA'
        if s <= ARF: return 'ARF-ARF'
        return 'IAA-ARF'
    fam_mean = {}
    for fkey in ('IAA-IAA', 'IAA-ARF', 'ARF-ARF'):
        vals = [r['obs_top50_apc'] for r in results
                if 'obs_top50_apc' in r and _fam(r) == fkey]
        fam_mean[fkey] = round(float(np.mean(vals)), 4) if vals else None
    print('家族分层均值:', fam_mean)

    verdict = ('SUPPORT' if (j1 >= 5 and p_mw < 0.05) else
               'REFUTED' if (j1 <= 2 and p_mw >= 0.05) else
               'MIXED/PARTIAL')
    print(f'\nJ1 逐对超中位: {j1}/{len(inter_v)} (对照中位 {ctrl_med:.4f}, 对照 n对={len(ctrl_v)})')
    print(f'J2 Mann-Whitney 单侧: p={p_mw:.4f}')
    print('判定:', verdict)

    json.dump({'meta': {'n_inter': len(inter_v), 'n_ctrl_clean': len(ctrl_v),
                        'ctrl_median': round(ctrl_med, 4)},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter_v)}',
                            'J2_p': round(float(p_mw), 4),
                            'J3_fam_mean': fam_mean},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
